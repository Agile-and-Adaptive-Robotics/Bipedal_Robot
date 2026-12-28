"""Static snapshot of signed chemical synapses. Does not advance neural or mechanical time."""
from pathlib import Path
import sys, os, json, csv, hashlib
W=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text('utf8'))
def save(k,names,rows,sources):
    with (W/(k+'.csv')).open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['source','target','sign','max_uS','reversal_mV','onset_mV','saturation_mV','modulation'])
        writer.writerows(rows)
    (W/(k+'_names.txt')).write_text('\n'.join(names))
    (W/(k+'_source.json')).write_text(json.dumps(dict(populations=len(names),nonzero_or_conditional_synapses=len(rows),sources={str(f):sha(f) for f in sources}),indent=2))
    print(k,len(names),len(rows))
def robots():
    for file,k in [('robot2372','robot2372'),('AARL_Y7','aarl')]:
        p=Path('D:/temp/robot_connectomes_20261212')/(file+'.json')
        n=read(p)
        rows=[]
        for e in n['edges']:
            x=e['synapse']
            rows.append([e['from'],e['to'],'+' if e['sign']=='exc' else '-',x['gmax_uS'],x['reversal_mV'],x['threshold_mV'],x['saturation_mV'],'static'])
        save(k,[x['label'] for x in n['nodes']],rows,[p,p.parent/'extract.py'])
        (W/(k+'_ports.json')).write_text(json.dumps(n['source_context']['input_ports'],indent=1))
    for branch in ('pelvic','torso'):
        b=Path('D:/temp/biw2l_visuals_dec10/network')
        p=b/(branch+'_edges.json');p2=b/(branch+'_names.json')
        rows=[[a,t,'+' if e>0 else '-',g,e,'','','initial pose'] for a,t,g,e in read(p) if g>0]
        save('biw2lvarplus_'+branch,read(p2),rows,[p,p2,b/'export_ledger.py'])
def refit(key):
    d=Path("D:/Users/Ben Bolen/ControllerTraining_20261104/four_muscle_refit")/key
    source=d/'source_snapshot'
    method=d/'archived_output_method'
    sys.path[:0]=[str(source),str(source/'controller_profiles_20261104'),str(method),'D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/w2l_cpg','D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal']
    import numpy as np
    sp=Path('D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal')
    sys.path.extend([str(sp/'functional_gait2392'),str(sp/'hunt_training')])
    if key=='syn6':
        import build_network_syn6 as y
        y.SYNERGY_NPZ=sp/'synergy_basis.npz'
        y.FSA_PHASE_NPZ=sp/'fsa_results/fsa_backsolve.npz'
        assert sha(y.SYNERGY_NPZ)==read(d/'SOURCE_HASHES.json')[str(y.SYNERGY_NPZ)]
    if key=='hunt':
        sys.path[:0]=[str(source/'hunt_training')]
        import controller as hc
        hc.H=sp/'hunt_training'
        hc.F.OUT=sp/'reports_20261028_functional_pf'
        assert sha(hc.H/'runs/step_A/winner.json')==read(d.parent/'w2lvar/SOURCE_HASHES.json')[str(hc.H/'runs/step_A/winner.json')]
        for k,v in read(d/'SOURCE_HASHES.json').items():
            if k.endswith('.json') and 'weights_snapshot' in k:assert sha(k)==v,k
    from controller_profiles_20261104 import profile as P
    from muscle_map import classify
    C=d/'training/C';D=d/'training/D';B=d/'training/B'
    cfg=read(C/'MANIFEST.json')['configuration']
    z=np.load(cfg['targets'],allow_pickle=False)
    assert sha(cfg['targets'])==cfg['targets_sha256']
    assert sha(C/'FINAL.json')==read(D/'MANIFEST.json')['fit_sha256']
    n=P.build(cfg['family'],z['act_names'].tolist(),options=cfg.get('hunt_options'),config=cfg['controller_profile'])
    if hasattr(n,'apply_weights'): n.apply_weights(1.)
    c=n.compiled
    names=P.nodes(n)
    static=read(d/'STATIC_CHECK.json')
    print('compiled',len(names),len(c.gmax),static['neurons'],static['chemical_slots'])
    assert len(names)==static['neurons'] and len(c.gmax)==static['chemical_slots']
    pars={**read(B/'FINAL.json')['parameters'],**read(D/'FINAL.json')['parameters']}
    gains=read(C/'FINAL.json')['best']['gains']
    r=n.command_runtime
    slots={int(i):j for j,i in enumerate(r.slots)}
    geo=set(n.geom_edges) if cfg.get('pose_recruitment_replay') else set()
    rows=[];disabled=[]
    for i,(a,b) in enumerate(zip(c.pre,c.post)):
        s,t=names[a],names[b]
        g=float(c.gmax[i]);v=float(c.reversal[i]);note='static'
        if s.startswith('V3E_') or (s.startswith('RG_E_') and t.startswith('V3E_')):g*=pars.get('commissural_E',1.)
        elif s.startswith(('CIN_F_','V2a_','V0V_','V0D_','INI_')) or (s.startswith('RG_F_') and t.startswith(('CIN_F_','V2a_','V0D_'))):g*=pars.get('commissural_F',1.)
        if t.startswith('MN_') and s.startswith('PF_') and not s.startswith('PF_IN'):
            g*=gains.get(classify(t[3:]).base,1.)*pars.get('ff_'+classify(t[3:]).groups[0],1.)
        if not P.central(t):
            for aff in ('Ia','II','Ib'):
                if s.startswith(aff+'_'):g*=pars.get('local_'+aff,1.)
        if t.startswith('MN_'):
            if s.startswith(('IBIN_','IBEXC_')):g*=pars.get('relay_Ib_output',1.)
            elif s.startswith(('IIX_','IIIN_')):g*=pars.get('relay_II_output',1.)
        if i in slots:
            j=slots[i];g=float(r.base[j])*pars.get(r.groups[j],1.)
            note='scaled by alpha'+(' and load' if r.ib[j] else '')
        if i in geo:note='pose-dependent'
        row=[s,t,'+' if v>0 else '-',g,v,c.elo[i],c.elo[i]+c.erange[i],note]
        if g>0:rows.append(row)
        else:disabled.append(row)
    name='biw2lvarplus' if key=='hunt' else key
    save(name,names,rows,[B/'FINAL.json',C/'FINAL.json',C/'MANIFEST.json',D/'FINAL.json',D/'MANIFEST.json',method/'motor_adapter.py',method/'replay_adapter.py',P.__file__,d/'STATIC_CHECK.json'])
    (W/(name+'_zero.json')).write_text(json.dumps(disabled))
if __name__=='__main__':
    if sys.argv[1]=='robots':robots()
    else:refit(sys.argv[1])

