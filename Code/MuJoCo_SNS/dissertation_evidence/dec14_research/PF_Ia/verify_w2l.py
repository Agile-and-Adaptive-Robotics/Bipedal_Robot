"""Read the archived trials. Reconstruct synaptic currents at stored states only."""
import csv
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np

HERE = Path(__file__).resolve().parent
MODELS = Path('D:/GitHub/Bipedal_Robot/Neuromechanical_Models')
ASIM = MODELS / 'W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer.asim'
CAMPAIGN = Path('D:/Users/Ben Bolen/NeuroCampaign_20261031/LiDeng_W2L_20261104')
REPEAT = CAMPAIGN / 'fresh_repeat/W2L_VirtualWalker_Newer/repeat'
SNS = Path('D:/temp/dec14_review/crossed')
names = ['Native W2L108', 'Bilateral SNS on Li']

def read_json(path):
    return json.loads(path.read_text('utf-8-sig'))

def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def native():
    evidence = read_json(CAMPAIGN / 'FRESH_VERIFICATION.json')
    trial = read_json(REPEAT / 'RESULT.json')
    assert sha(ASIM) == sha(ASIM.with_name(ASIM.stem+'_Standalone.asim')) == trial['source_sha256']
    assert trial['neurons'] == 108 and trial['nonspiking_edges'] == 216
    assert trial['feedback'] and trial['failure'] is None and trial['duration_completed_s'] == 10
    assert trial['v3_output_scale'] == 1 and trial['ankle_pf_crossed']
    assert evidence['all_numeric_arrays_byte_exact'] and all(evidence['arrays'].values())
    assessment = evidence['assessment']
    assert [assessment['legs'][s]['unloaded_clear_swings'] for s in 'LR'] == [8, 7]
    assert assessment['alternating_swing_transitions'] == 14
    root = ET.parse(ASIM)
    neurons = {x.findtext('ID'): x.findtext('Name') for x in root.iter('Neuron')}
    raw_names = list(neurons.values())
    # Two Renshaw cells share a drawing label. Keep their IDs separate. Neither
    # participates in the selected connections. Preserve their XML column order.
    duplicate = 'L Knee MN ext RE'
    assert raw_names.count(duplicate) == 2
    for uid in neurons:
        if neurons[uid] == duplicate:
            neurons[uid] += ' ['+uid+']'
    rest = {neurons[n.findtext('ID')]: float(n.findtext('RestingPot')) for n in root.iter('Neuron')}
    types = {t.findtext('ID'): t for t in root.iter('SynapseType')}
    assert len(neurons) == len(rest) == 108
    assert all(float(n.findtext('Size')) == 1. for n in root.iter('Neuron'))
    graph = {}
    for c in root.iter('Connexion'):
        key = (neurons[c.findtext('SourceID')], neurons[c.findtext('TargetID')])
        t = types[c.findtext('SynapseTypeID')]
        assert t.findtext('Type') == 'NonSpikingChemical'
        fields = [float(t.findtext(k)) for k in ['SynAmp', 'Equil', 'ThreshV', 'SaturateV']]
        graph[key] = fields + [c.findtext('ID')]
    assert len(graph) == 216
    assert all(graph[a,b][:4]==[.5,-40.,-60.,-55.] for a,b in graph
               if ' PF ' in a and b.endswith(' Ia'))
    assert all(graph[a,b][:4]==[2.,-100.,-60.,-40.] for a,b in graph
               if a.endswith(' Ia') and ' MN ' in b)
    # PF-to-MN targets and gains changed in this experiment. They are outside
    # the pathways analysed below. All contact strengths use the saved edits.
    for r in trial['contact_edge_edits']:
        k = r['source'], r['target']
        assert graph[k][0] == r['source_gmax_uS']
        graph[k][0] = r['effective_gmax_uS']
    rec = trial['recruitment']
    for r in rec['toe_mn_edges']:
        graph[r['source'], r['target']][0] = r['effective_gmax_uS']
    assert len(rec['toe_mn_edges']) == 2
    assert len(trial['ankle_phase_edits']) == 4
    adapters = {neurons[a.findtext('TargetID')]: a.findtext('SourceDataType')
                for a in root.iter('Adapter') if a.findtext('Type')=='PhysicalToNode'
                and a.findtext('Enabled') == 'True'}
    for s in 'LR':
        for j in ['Hip', 'Knee','Ank']:
            for phase in ['flx','ext']:
                assert adapters[f'{s} {j} {phase} Ia IN'] == 'Ia'
                assert adapters[f'{s} {j} {phase} Ib'] == 'Tension'
        for j in ['Hip','Knee']:
            assert adapters[f'{s} {j} flx II'] == 'II'
    assert sum(a.endswith(' II relay') and t=='II' for a,t in adapters.items()) == 12
    with np.load(REPEAT / 'trajectory.npz') as f:
        keep = f['t'] >= 1
        assert f['neuron_names'].tolist() == raw_names
        V = dict(zip(neurons.values(), f['neuro'][keep].T))
        assert not np.any(f['harness_force']) and len(V) == len(rest)
        for channel,group in [('rail_force_world','rails'), ('guide_force_world','guides')]:
            up = np.maximum(f[channel][keep,1], 0.).mean() / (9.81 * trial['robot_mass_kg'])
            assert np.isclose(up, evidence['measured_assistance'][group]['upward_BW'])
    return graph, rest, V, 1, 10

def bilateral():
    cfg = read_json(SNS / 'final/settings.json')
    assert cfg['stage'] == 5 and cfg['tag'] == 'long_plane_thresh_3_08'
    assert not cfg['block'] and cfg['support'] == 0 and not cfg['guide']
    assert sha(SNS/'final/synapses.csv') == sha(HERE.parent/'netdata/w2l.csv')
    repeat = next(r for r in read_csv(SNS/'repeat_checks.csv') if r['tag']==cfg['tag'])
    assert repeat['exact']=='True' and repeat['reason']=='completed'
    scores = next(r for r in read_csv(SNS/'ground_audit.csv') if r['trial']==cfg['tag'])
    assert [int(scores[k]) for k in ('count_L','count_R','cycles_L','cycles_R')] == [21,22,20,21]
    assert round(float(scores['progress_m']),3)==15.681 and scores['alternating']=='True'
    assert all(float(scores[k]) == 0 for k in ['peak_fore_aft_force_N','mean_vertical_fraction','peak_pitch_moment_Nm'])
    graph={}
    for i,r in enumerate(read_csv(SNS/'final/synapses.csv'),2):
        fields = [float(r[k]) for k in ['conductance_uS','reversal_mV','threshold_mV','saturation_mV']]
        assert (r['sign']=='exc') == (fields[1]>0)
        graph[r['source'],r['destination']] = fields + [f'final/synapses.csv line {i}']
    assert all(graph[a,b][:4]==[.5,8.,0.,5.] for a,b in graph
               if ' PF ' in a and b.endswith(' Ia'))
    for tab in [SNS/'synapses.csv', SNS.parent/'variant/synapses.csv']:
        fixed = {(r['source'],r['destination']): [float(r[k]) for k in
                  ['conductance_uS','reversal_mV','threshold_mV','saturation_mV']]
                 for r in read_csv(tab) if ' PF ' in r['source'] and r['destination'].endswith(' Ia')}
        assert len(fixed)==12 and all(graph[k][:4]==v for k,v in fixed.items())
    with np.load(SNS/'runs'/(cfg['tag']+'.npz')) as f:
        keep = np.arange(f['V'].shape[0]) * float(f['dt']) >= 2
        V = dict(zip(f['cell'], f['V'][keep].T))
        assert len(V)==100 and len(graph)==208
        assert np.all(np.abs(f['sense'][keep]).max(axis=0)>0)
    return graph, {n:0. for n in V}, V, 2, 30

def category(a,b):
    central = ' RG ' in b or ' PF ' in b
    if ' PF ' in a and b.endswith(' Ia'): return 'PF to Ia interneuron'
    if a.endswith(' Ia') and ' MN ' in b: return 'Ia interneuron to MN'
    if a.endswith(' Ia IN') and b.endswith(' Ia'): return 'Ia afferent to interneuron'
    if a.endswith(' II relay') and ' MN ' in b: return 'II relay to MN'
    if a.endswith((' heel Ib IN',' contact')) or b.endswith(' heel Ib IN'): return 'Contact and heel pathway'
    if central and a.endswith((' Ia',' Ia IN',' Ib',' II')): return 'Muscle feedback to RG or PF'
    if a.endswith((' V3',' c1',' CIN')) or b.endswith((' V3',' c1',' CIN')): return 'Commissural'
    if central and a.endswith(' IN') and (' RG ' in a or ' PF ' in a): return 'RG or PF interneuron to half-center'

def pathways(model, graph, rest, V, start, end):
    result=[]
    for (a,b),(g,E,lo,hi,ref) in graph.items():
        label = category(a,b)
        if not label: continue
        mirror = lambda x: ('R' if x.startswith('L ') else 'L') + x[1:]
        assert graph[mirror(a),mirror(b)][:4] == [g,E,lo,hi], (a,b)
        assert hi>lo and g>0 and np.all(np.isfinite(V[a]+V[b]))
        opened = np.clip((V[a]-lo)/(hi-lo),0.,1.)
        I = g * opened * (E-V[b])
        kind = 'excitation' if E>rest[b] else 'shunting at rest' if E==rest[b] else 'inhibition'
        if label in ['PF to Ia interneuron','Ia interneuron to MN','Muscle feedback to RG or PF']:
            if kind=='excitation':
                assert I.max()>0 and I.min()>=0
            else:
                assert I.min()<0 and I.max()<=0
        result.append(dict(model=model, pathway=label, source=a, target=b, target_effect_at_rest=kind,
                   gmax_uS=g, E_mV=E, onset_mV=lo, saturation_mV=hi, pre_rest_mV=rest[a],
                   post_rest_mV=rest[b], start_s=start, end_s_exclusive=end, states=len(I),
                   peak_open_fraction=round(float(opened.max()),9), minimum_nA=round(float(I.min()),9),
                   maximum_nA=round(float(I.max()),9), source_reference=ref))
    for name,n in [('PF to Ia interneuron',12), ('Ia interneuron to MN',12),
                   ('Muscle feedback to RG or PF',24), ('Ia afferent to interneuron',12)]:
        assert sum(r['pathway']==name for r in result)==n
    for side in 'LR':
        other = 'R' if side=='L' else 'L'
        for joint in ['Hip','Knee','Ank']:
            for phase, opposite in [('ext','flx'), ('flx','ext')]:
                pf = 'Hip' if joint=='Hip' else 'Knee'
                feedback = f'{side} {joint} {phase} Ia'
                assert graph[f'{side} {pf} PF {phase}',feedback][1]>rest[feedback]
                mn = f'{side} {joint} MN {opposite}'
                assert graph[feedback,mn][1] <= rest[mn]
        for layer in ['RG','Hip PF','Knee PF']:
            for phase, opposite in [('ext','flx'), ('flx','ext')]:
                hc = f'{side} {layer} {opposite}'
                assert graph[f'{side} {layer} {phase} IN',hc][1] < rest[hc]
            if model == names[0]:
                for j in (['Hip','Knee'] if layer=='RG' else [layer.split()[0]]):
                    for src,phase in [('flx Ia','flx'),('flx II','flx'),('ext Ib','ext')]:
                        hc = f'{side} {layer} {phase}'
                        assert graph[f'{side} {j} {src}',hc][1]>rest[hc]
            else:
                for src,phase,exc in [('Hip flx Ia IN','ext',False),('Hip flx II','ext',False),
                                      ('Hip ext II','flx',False),('Ank ext Ib','ext',True)]:
                    t = f'{side} {layer} {phase} IN'
                    assert (graph[f'{side} {src}',t][1]>rest[t])==exc
        cin = 'V3' if model==names[0] else 'ext CIN'
        t = f'{other} RG ext IN'
        assert graph[f'{side} {cin}', t][1]>rest[t]
    return result

if __name__=='__main__':
    rows=pathways(names[0],*native())+pathways(names[1],*bilateral())
    rows.sort(key=lambda r:(r['model'],r['pathway'],r['source'],r['target']))
    with (HERE/'W2L_pathways.csv').open('w',newline='',encoding='utf-8-sig') as out:
        writer=csv.DictWriter(out,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(f'Verified {len(rows)} selected projections across both models from existing recordings.')
