"""Read-only source and saved voltage audit. Rebuilds tables in this script's folder.
Run with D:/Anaconda/envs/myo/python.exe -B audit.py. No controller code executed.
"""
from pathlib import Path
import collections, csv, json, hashlib, re
from xml.etree import ElementTree as XML
import numpy as np

HERE=Path(__file__).resolve().parent
U=Path('D:/Users/Ben Bolen')
REPO=Path('D:/GitHub/Bipedal_Robot')
S=REPO/'Code/MuJoCo_SNS/spinal'
F=S/'functional_subnetwork_review'
TR=U/'ControllerTraining_20261104/four_muscle_refit'
A=Path('C:/Users/Ben Bolen/Dissertation_Handoff/Advisor_Scoring')
W=HERE.parent
N=W/'netdata'
L=Path('D:/temp/dec14_review/crossed')
refs={}
def digest(p):
    p=Path(p)
    if p.as_posix() not in refs:refs[p.as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
    return refs[p.as_posix()]
def js(p):
    digest(p)
    return json.loads(p.read_text('utf-8-sig'))
def rows(p):
    digest(p)
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def arr(p):
    digest(p)
    return np.load(p,allow_pickle=False)
def write(filename,data):
    with (HERE/filename).open('w',newline='',encoding='utf-8-sig')as f:
        out=csv.DictWriter(f,fieldnames=list(data[0]));out.writeheader();out.writerows(data)
def source(p,text):
    digest(p);assert text in p.read_text('utf-8-sig'), (p,text)
def maximum(a):return float(np.max(np.abs(a)))

def native(walker):
    f=F/('W2L108' if walker else 'rat134')
    asim=(REPO/'Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer.asim' if walker else
      U/'NeuroCampaign_20261031/subnetworks/Rat132_bounded_diagnostic/Curated134_ReceptorGeometry/Rat134_ReceptorGeometry.asim')
    digest(asim)
    z=XML.parse(asim)
    names={n.findtext('ID'):n.findtext('Name')for n in z.iter('Neuron')}
    conns={t.findtext('ID'):t for t in z.iter('Connexion')}
    syn={t.findtext('ID'):t for t in z.iter('SynapseType')}
    table=rows(f/('native_edges.csv' if walker else 'edges.csv'))
    assert len(table)==len(conns)
    E={}
    for t in table:
        c=conns[t['id' if walker else 'ID']]
        a,b=c.findtext('SourceID'),c.findtext('TargetID')
        assert a==t['source_id' if walker else 'SourceID'] and b==t['target_id' if walker else 'TargetID']
        spec=syn[c.findtext('SynapseTypeID')]
        fields=XML.fromstring(t['effective_type_xml'])if walker else None
        keys=['SynAmp','Equil','ThreshV','SaturateV']
        vals=tuple(float(spec.findtext(k)) for k in keys)
        assert vals==tuple(float(fields.findtext(k)if walker else t['type/'+k])for k in keys)
        E[(names[a],names[b])]=vals
    inputs=[]
    for a in z.iter('Adapter'):
        if a.findtext('Type')!='PhysicalToNode':continue
        node=names[a.findtext('TargetID')]
        gains=[float(a.findtext('Gain/'+item,'0')) for item in ('A','B','C','D','LowerOutput','UpperOutput')]
        inputs.append(dict(model='W2L108' if walker else 'Rat134',source_type=a.findtext('SourceDataType'),
            destination=node,enabled=a.findtext('Enabled'),any_nonzero_coefficient_or_limit=any(gains)))
    return E,inputs

def get_graph(k):
    p=N/(k+'.csv'); E={}
    for r in rows(p):
        a,b=r['source'],r.get('target',r.get('destination'))
        strength=float(r.get('max_uS',r.get('conductance_uS')))
        rev=float(r['reversal_mV'])
        assert strength>0 and (r['sign'] in ('exc','+'))==(rev>0)
        E[a,b]=(strength,rev,r.get('onset_mV',r.get('threshold_mV')),r.get('saturation_mV'))
    assert len(E)==len(rows(p))
    if k=='w2l':
        assert digest(p)==digest(L/'final/synapses.csv')
        return E
    for path,h in js(N/(k+'_source.json'))['sources'].items():assert digest(path)==h,path
    if k=='biw2lvarplus_pelvic':
        raw=js(Path('D:/temp/biw2l_visuals_dec10/network/pelvic_edges.json'))
        assert {key:v[:2] for key,v in E.items()}=={(a,b):(g,rev) for a,b,g,rev in raw if g>0}
    if k in ('robot2372','aarl'):
        source_graph=js(Path('D:/temp/robot_connectomes_20261212')/('AARL_Y7.json'if k=='aarl'else'robot2372.json'))
        assert {key:v[:2] for key,v in E.items()}=={(e['from'],e['to']):(e['synapse']['gmax_uS'],e['synapse']['reversal_mV'])for e in source_graph['edges']}
        ports=js(N/(k+'_ports.json'))
        assert len([r for r in ports if r['target'].startswith('Ia_') and r['gain']>0])==54
    return E

def recorded(k):
    if k=='w2l':
        cfg=js(L/'final/settings.json')
        assert cfg['hom'] and cfg['stage']==5 and not cfg['block']
        log=arr(L/'runs'/(cfg['tag']+'.npz'))
        t=np.arange(log['V'].shape[0])*float(log['dt'])
        volts=dict(zip(log['cell'].tolist(),log['V'][t>=2].T))
        Ia={name:maximum(current)for name,current in zip(log['sensors'],log['sense'][t>=2].T)if name.endswith(' Ia IN')}
        assert len(Ia)==12 and all(x>0 for x in Ia.values())
        return volts,Ia
    case=TR/('hunt' if k=='biw2lvarplus' else k)
    if not case.is_dir():return {},{}
    cfg=js(case/'training/C/MANIFEST.json')['configuration']
    source(case/'archived_output_method/replay_adapter.py',"encoded = dict(Ia=params.AFF['ia_gain']")
    source(case/'source_snapshot/params.py','ia_gain=1.6')
    log=arr(case/'training/D/BEST_TRACE.npz')
    mask=log['t']>=2*cfg['target_period_s']
    volts=dict(zip(log['pf_names'].tolist(),log['pf'][mask].T))
    tar=Path(cfg['targets']);assert digest(tar)==cfg['targets_sha256']
    data=arr(tar)
    query=cfg['target_start_s']+log['t'][mask]%cfg['target_period_s']
    Ia={'Ia_'+a:maximum(1.6*np.clip(np.interp(query,data['t'],v)/.6,-1.,1.))
        for a,v in zip(data['act_names'].tolist(),data['velocity'].T)}
    assert len(Ia)==92 and all(v>0 for v in Ia.values())
    return volts,Ia

for path,term in [(TR/'syn6/source_snapshot/build_network_syn6.py','if G["iain_pf_gate"] > 0.0'),
 (TR/'syn6/source_snapshot/params.py','iain_pf_gate=0.0'),
 (TR/'s3k/source_snapshot/build_network.py','self.ia_in = bool(G["ia_in"] > 0.0)'),
 (TR/'w2lvar/source_snapshot/build_network_w2lvar.py','n.add_connection(_syn(0.5, exc=True), gate_f, iain)'),
 (TR/'hunt/source_snapshot/functional_gait2392/network.py',"names[c['destination']]=='IaIN_'+act"),
 (S.parent/'robotbody_curriculum.py','u[self.sens["Ia"]] = p["speed"]'),
 (A/'Dec11_CAD_Stepping/y7/cad_physical_allocator.py',"currents[ports['Ia_'+name]]"),
 (S/'runner.py','u[iport[f"Ia_{a}"]] = max(g_ia[i] * vel_norm[i], 0.0)'),
 (L/'plane.py','sensor.maskIa')]:
    source(path,term)

summ=[];direct=[];audit=[];native_inputs=[];samples=[]
controllers=[('W2L','w2l'),('W2Lvar','w2lvar'),('s3k','s3k'),('syn6','syn6'),('BiW2Lvar+','biw2lvarplus_pelvic'),
             ('robot2372','robot2372'),('AARL-biped-model','aarl'),('W2L108','native108'),('Rat134','native134'),('BiW2Lvar+ D','biw2lvarplus')]
for name,k in controllers:
    if k.startswith('native'):
        E,inputs=native(k=='native108')
        native_inputs.extend(inputs)
    else:E=get_graph(k)
    z=N/(k+'_zero.json')
    zero=js(z)if z.exists()else []
    volts,Ia=recorded(k)
    for n,v in Ia.items():samples.append(dict(model=name,input=n,absolute_peak_nA=v,origin='saved input' if k=='w2l'else'from recorded velocity'))
    if k in ('w2l','native108'):
        interneuron=lambda n:n.endswith(' Ia')
        sensory=lambda n:n.endswith(' Ia IN')
        motor=lambda n:' MN ' in n and not n.endswith(' RE')
    elif k=='native134':
        interneuron=lambda n:bool(re.search(r'\sIa\s+(EXT|FLX)\s*$',n))
        sensory=lambda n:n.endswith(' Ia') and n.startswith(('RH_','LH_'))
        motor=lambda n:' MN ' in n
    else:
        interneuron=lambda n:n.startswith('IaIN_')
        sensory=lambda n:n.startswith('Ia_')
        motor=lambda n:n.startswith('MN_')
    pf=lambda n:'PF' in n and '_IN_' not in n and not n.endswith(' IN')
    cells={i for a,b in E for i in (a,b) if interneuron(i)}
    projections=[(a,b)for a,b in E if pf(a)and interneuron(b)]
    relays=[(a,b)for a,b in E if a.strip() in ['LH_BFP IN EXT','LF_RF IN EXT']and interneuron(b)]
    sources=collections.Counter(a for a,b in projections)
    off=[]; viable=0
    for a,b in projections+relays:
        g,v,on,sat=E[a,b];assert g==.5 and v> -60
        out=[t for s,t in E if s==b and motor(t)]
        active='';peak=''
        if a in volts:
            fraction=np.clip((volts[a]-float(on))/(float(sat)-float(on)),0,1)
            active=bool(np.any(fraction>0))
            if not active:off.append(a)
            if b in volts:peak=maximum(g*fraction*(v-volts[b]))
        if out:viable+=1
        direct.append(dict(model=name,source=a,target=b,classification='direct PF'if (a,b)in projections else 'biarticular relay',
            gmax_uS=g,reversal_mV=v,onset_mV=on,saturation_mV=sat,
            presynaptic_max_mV=float(volts[a].max())if a in volts else '',above_threshold=active,peak_abs_current_nA=peak,
            downstream_inhibitory_MN_count=len(out)))
    sensory_pairs=[(a,b)for a,b in E if sensory(a)and interneuron(b)]
    mn_pairs=[(a,b)for a,b in E if interneuron(a)and motor(b)]
    bypass=[(a,b)for a,b in E if sensory(a)and motor(b)and E[a,b][1]<0]
    assert all(E[a,b][1]<0 for a,b in mn_pairs)
    missing=[]
    fig=W/'Connectomes'/name/(name+'_B.sns.json')
    if fig.is_file():
        doc=js(fig)
        ns={x['id']:x['source_id']for x in doc['nodes']}
        shown={(ns[e['fromId']],ns[e['toId']])for e in doc['edges']if e['sign']!='physical'}
        assert all((a,b)in E for a,b in shown)
        for a,b in projections:
            if b in ns.values():
                status='drawn' if (a,b)in shown else 'source block missing' if a not in ns.values()else 'wire missing'
                audit.append(dict(model=name,presynaptic=a,destination=b,figure_status=status))
                if status!='drawn':missing.append((a,b))
    summ.append(dict(model=name,Ia_interneurons=len(cells),PF_to_IaIN=len(projections),biarticular_relay_to_IaIN=len(relays),
      Ia_afferent_to_IaIN=len(sensory_pairs),IaIN_to_MN_inhibitory=len(mn_pairs),direct_Ia_to_MN_inhibitory=len(bypass),
      PF_to_IaIN_zero=sum(pf(r[0])and interneuron(r[1])for r in zero),IaIN_to_MN_zero=sum(interneuron(r[0])and motor(r[1])for r in zero),
      PF_or_relay_targets_with_MN_output=viable,subthreshold_PF_sources=' '.join(sorted(set(off))),
      B_missing_PF_to_depicted_IaIN=len(missing) if fig.exists() else ''))
write('summary.csv',summ)
write('pf_to_ia.csv',direct)
write('figure_B.csv',audit)
write('native_adapters.csv',native_inputs)
write('input_peaks.csv',samples)
(HERE/'source_hashes.json').write_text(json.dumps(refs,indent=2),encoding='utf8')
for s in summ:print(', '.join(str(x)for x in s.values()))
