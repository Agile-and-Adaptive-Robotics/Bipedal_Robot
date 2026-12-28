"""Read-only checks of saved states and settings. Write fresh CSV indexes and source hashes. No simulations."""
from pathlib import Path
import csv, hashlib, json, collections
import numpy as np
base=Path(__file__).resolve().parent
rr=base/'runs'
ss=base/'search'
def read(p):return json.loads(p.read_text(encoding='utf8'))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as fp:
        for chunk in iter(lambda:fp.read(1048576),b''):h.update(chunk)
    return h.hexdigest()
def save(name,rows):
    with (base/name).open('w',newline='',encoding='utf8') as fp:
        w=csv.DictWriter(fp,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)
def same(a,b):
    with np.load(a) as x,np.load(b) as y:
        assert sorted(x.files)==sorted(y.files)
        for k in x.files:
            X,Y=x[k],y[k]
            assert X.dtype==Y.dtype and np.array_equal(X,Y),(a,k)
            if X.dtype.kind=='f':assert np.isfinite(X).all(),(a,k)
        return len(x.files)
rows=[];reps=[];scores=[]
for p in sorted(rr.glob('*.json')):
    c=read(p);g=c['settings'];t=p.stem
    assert g['tag']==t and p.with_suffix('.npz').exists()
    typ='repeat' if t.startswith('verify_') else 'retained'
    if t.startswith('time'):typ='timing candidate'
    if t=='fit_air':typ='selected from time3'
    if (ss/p.name).exists():typ='retained from search'
    if t.startswith('same_') and not t.startswith('same_phase'):
        old=read(base.parent/'variant'/'runs'/p.name[5:])['settings']
        assert dict(g,tag=old['tag'])==old,t
    rows.append(dict(trial=t,source=typ,stage=g['stage'],planar=c.get('planar',False),duration=g['dur'],completed=c['completed_s'],reason=c['reason'],wall=c['wall_s'],sha256=sha(p.with_suffix('.npz'))))
    if p.with_suffix('.check').exists():
        r=read(p.with_suffix('.check'))
        rp=rr/('verify_'+p.name);b=read(rp)
        assert b['settings']==dict(g,tag='verify_'+t)
        assert b['reason']==c['reason'] and r['exact'] and r['tag']==t
        assert same(p.with_suffix('.npz'),rp.with_suffix('.npz'))==r['array_count']
        reps.append(r)
assert len(reps)==30
assert read(base/'final/settings.json')==read(rr/'long_plane_thresh_3_08.json')['settings']
assert same(rr/'time3.npz',rr/'fit_air.npz')
for p in sorted(ss.glob('*.score')):
    r=read(p);t=p.stem;c=read(p.with_suffix('.json'))
    assert c['settings']['tag']==r['trial']==t
    assert p.with_suffix('.npz').exists() and c['reason']==r['reason']
    if (rr/p.with_suffix('.npz').name).exists():same(p.with_suffix('.npz'),rr/p.with_suffix('.npz').name)
    scores.append(dict(batch=t.split('_')[0],**r,wall_s=c['wall_s'],sha256=sha(p.with_suffix('.npz'))))
assert len(scores)==472
save('trial_index.csv',rows);save('repeat_checks.csv',reps);save('optimization.csv',scores)
sp=Path('D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal')
st=Path('D:/temp/zcode_pass_20261212/li_statics_w2l_li_r2')
files=[*base.glob('*.py'),*base.glob('*.xml'),base/'w2l_li_muscles.json',base/'final/settings.json',base/'final/synapses.csv',base.parent/'wiring/sensor_variant.py',sp/'w2l_cpg/build_w2l_net.py',sp/'w2l_li/animatlab_muscle.py',st/'results.json',st/'tables/T1_muscles.csv']
files.extend([base.parent/'wiring/sensor.py',*sorted((sp/'fsa_transfer').glob('*.py')),
              sp/'w2l_li/w2l_li_muscles.json',sp.parents[2]/'Neuromechanical_Models/Walker_2_Layer_CPG_BilateralRG/Walker_2_Layer_CPG_BilateralRG.aproj'])
(base/'source_hashes.json').write_text(json.dumps({(p.relative_to(base.parent) if p.is_relative_to(base.parent) else p).as_posix():sha(p) for p in files},indent=2))
print('array comparisons',sum(r['array_count'] for r in reps),'checked',len(reps),'distinct PIDs',len({r['process_id'] for r in reps}))
for k in sorted({x['batch'] for x in scores}):
    subset=[s for s in scores if s['batch']==k]
    print(k,len(subset),collections.Counter(v['reason'] for v in subset),round(sum(s['wall_s'] for s in subset),2),'s summed')
    if k=='long':
        for r in subset:print(r['trial'],r['t'],round(r['peak'],3),r['bad'],r['L'],r['R'])
for x in rows:
    if x['source']=='retained' and x['reason']!='completed':print(x['trial'],x['reason'],x['completed'])
