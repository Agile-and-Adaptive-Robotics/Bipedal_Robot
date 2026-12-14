"""Recompute margins and cross-check the saved dense trials. Input distances are in metres."""
from pathlib import Path
from itertools import combinations
import csv,json,sys
import numpy as np
from scipy.io import loadmat
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[3]/'Functional_Routing_20261027/campaign_20261103'))
from fr_wholeLegPack import distances
def table(name):
    return np.genfromtxt(D/name,delimiter=',',names=True,encoding='utf8')
def write(name,rows):
    with (D/name).open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def readjs(stem):
    return json.loads((D/(stem+'.json')).read_text())
def load(stem):
    return loadmat(D/(stem+'.mat'),simplify_cells=True)
def audit():
    t=table('rail_dense.csv'); old=table('../PathAudit/lumbar_2d.csv')
    for key in ['E','B','R','human_E','human_B']:assert np.allclose(old[key],t[key])
    assert len(t)==4331 and np.all(t['R']==0)
    assert 'Rail fresh repeat exact.' in (D/'rail_verify_-1.log').read_text()
    cfg=readjs('rail_dense')
    mounts=[];lines=[];radii=[];torque=[];raw={}
    for i in range(1,7):
        b=load(f'dense_line_{i}')['line'];d=load(f'verify_line_{i}')['line']
        for name in ['F','strain','points','ok','tau','L']:assert np.array_equal(b[name],d[name])
        assert b['ok'].all() and b['F'].min()>0 and b['strain'].min()>=0 and b['strain'].max()<=.24
        caps=b['caps'];p=np.array([np.r_[s['p1'],s['p2']] for s in caps]);r=np.array([s['r'] for s in caps])
        lines.append(p);radii.append(r);torque.append(b['tau'])
        a=b['points'];bias=b['L'].max()-.016-.00393737-b['rest']-b['tendon']
        z=dict(hole=i,G=b['G'],L0_mm=b['rest']*1000,tendon_mm=b['tendon']*1000,
          length_shortfall_mm=1000*bias,peak_D_mm=r.max()*2000,min_tendon_N=b['F'].min(),max_tendon_N=b['F'].max(),
          min_strain_pct=100*b['strain'].min(),max_strain_pct=100*b['strain'].max(),
          axial_gap_mm=1000*b['fit'],extra_bone_gap_mm=1000*b['gap'])
        z.update({k+'_'+axis+'_mm':1000*x for k,pt in zip(['pelvis','torso'],a) for axis,x in zip('xyz',pt)})
        mounts.append(z)
        for key in ['F','L','strain']:raw[key+str(i)]=b[key]
    write('lumbar_mounts.csv',mounts)
    gap_rows=[]
    for i,j in combinations(range(6),2):
        gap=1000*(distances(lines[i],lines[j])-radii[i]-radii[j]);k=gap.argmin()
        gap_rows.append(dict(first=i+1,second=j+1,min_gap_mm=gap[k],E_deg=t['E'][k],B_deg=t['B'][k],
                        below_3mm=int((gap<3).sum()),intersections=int((gap<0).sum())))
    write('lumbar_pairs.csv',gap_rows)
    assert all(row['intersections']==0 for row in gap_rows)
    print('Limiting pair',min(gap_rows,key=lambda row: row['min_gap_mm']))
    assert np.allclose(np.sum(torque,axis=0),np.array([t['rail_E'],t['rail_B']]).T)
    delta=np.stack([t['rail_'+key]*np.sign(t['human_'+key])-np.abs(t['human_'+key]) for key in 'EB'])
    assert np.allclose(delta.min(1),cfg['margin']) and (delta>=0).all()
    assert (t['all_active']==1).all() and (t['met']==1).all()
    raw=dict(extension_deg=t['E'],bending_deg=t['B'],human_extension_Nm=t['human_E'],human_bending_Nm=t['human_B'],
             rail_extension_Nm=t['rail_E'],rail_bending_Nm=t['rail_B'],all_active=t['all_active'],met=t['met'],**raw)
    np.savetxt(D/'lumbar_angles.csv',np.column_stack(list(raw.values())),header=','.join(raw.keys()),delimiter=',',comments='',fmt='%.12g')
    w=np.where(np.isin(t['E'],[-20,15]),.5,1)*np.where(abs(t['B'])==15,.5,1)
    print('Baseline active, both, weighted %',*[100*np.average(old[k],weights=w) for k in ('active','both')])
    rows=[]
    for kind,g,axes in [('cam',3,['knee']),('semi',2,['hip','knee']),('calf',3,['knee','ankle'])]:
        assert 'all finalists exact in fresh MATLAB process' in (D/(kind+'_verify.log')).read_text()
        for v in readjs(kind+'_summary'):
            j=v['G'];arr=table(f'{kind}_G{j}.csv')
            assert arr['met'].sum()==v['both_n'] and arr['active'].sum()==v['active_n'] and len(arr)==v['n']
            row=dict(group=kind,G=j,count=v['count'],L0_mm=1000*v['L'],tendon_mm=1000*v['T'],active=v['active_n'],met=v['both_n'],poses=v['n'],
                     hip_margin_Nm='',knee_margin_Nm='',ankle_margin_Nm='')
            for axis,margin in zip(axes,np.atleast_1d(v['margin'])):
                robot,target,arm=('robot_Nm','target_Nm','arm_m') if kind=='cam' else ('robot_'+axis+'_Nm',axis+'_target_Nm','arm_'+axis+'_m')
                assert np.allclose(arr[robot],arr['N_per_line']*v['count']*arr[arm])
                assert np.isclose(margin,(arr[robot]*np.sign(arr[target])-abs(arr[target])).min())
                row[axis+'_margin_Nm']=margin
            if j==g:
                assert v['active_n']==v['both_n']==v['n']
                print('One fewer for this geometry',kind,v['hitsByCount'][v['count']-2],v['n'])
            rows.append(row)
    write('leg_comparison.csv',rows)
    p=list(csv.DictReader((D/'pack_candidates.csv').open()))
    assert len(p)==72 and not any(row['clear']=='True' for row in p)
    assert (D/'pack_candidates.csv').read_bytes()==(D/'repeat_pack_candidates.csv').read_bytes()
    print('All checks passed.')
if __name__=='__main__':audit()
