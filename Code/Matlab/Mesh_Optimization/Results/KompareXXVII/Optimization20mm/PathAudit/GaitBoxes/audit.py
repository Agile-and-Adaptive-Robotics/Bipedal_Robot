"""Check the archived 27 routes and extract the saved right-side torque surfaces."""
from pathlib import Path
import sys,csv,json
import numpy as np
from scipy.io import loadmat
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent))
from paths import MODEL,ROOT,BASE,osim,station,setpose
Z=BASE/'Recheck'
K=BASE.parent
OLD=ROOT/'tmp/paper_bridge/capability_table_20261022'
def mat(p):return loadmat(p,simplify_cells=True)
def rows(p):
    with p.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(row for row in f if not row.startswith('#')))
def write(name,items):
    with (D/name).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=items[0].keys());w.writeheader();w.writerows(items)
def record(text):
    print(text,flush=True)
    with (D/'CHECKPOINT.md').open('a',encoding='utf8') as fp:fp.write('- '+text+'\n')
def readmot(p):
    lines=p.read_text().splitlines()
    n=next(i for i,x in enumerate(lines) if x.strip()=='endheader')
    assert any(x.strip().lower()=='indegrees=yes' for x in lines[:n])
    a=np.genfromtxt(p,skip_header=n+1,names=True)
    assert np.all(np.diff(a['time'])>0) and all(np.isfinite(a[k]).all() for k in a.dtype.names)
    return a
labels=['normal']+['crouch'+str(i) for i in range(1,5)]
motions={n:readmot(MODEL.parent/'Tutorial1'/(n+'.mot')) for n in labels}
def gaits():
    data=[]
    for n,d in motions.items():
        file=MODEL.parent/'Tutorial1'/(n+'.mot')
        installed=Path.home()/'Documents/OpenSim/4.6/Models/Gait2392_Simbody/Tutorial1'/file.name
        if installed.exists():np.testing.assert_array_equal(d,readmot(installed))
        header=int(next(l.split('=')[1] for l in file.read_text().splitlines() if l.startswith('nRows=')))
        for k in d.dtype.names:
            if k.endswith('_r') or k.startswith('lumbar'):
                data.append(dict(file=file.name,coordinate=k,minimum_deg=d[k].min(),maximum_deg=d[k].max(),samples=len(d),header_rows=header))
    write('gait_ranges.csv',data)
    record('Verified all five motion files. Read '+str([len(d) for d in motions.values()])+' samples from the numeric rows.')
def footcheck(s,id,side,site,heel,mtp):
    k=s['spec']['kin'];P=s['points'];T=s['T'];shift=k['rowFolds']
    orig=mat(ROOT/'tmp/old_code_copy_20261022/AttachPoints_Robot.mat')
    points=s['spec']['notes'].split('points [')[1].split(']')[0].split()
    np.testing.assert_allclose(P-shift,np.array([orig[pt] for pt in points]),atol=1.e-10)
    a,b=s['spec']['cross']-1
    assert np.allclose(P,s['spec']['points'])
    piv=T[:3,3,:,1].T
    if id in [13,14]:
        assert np.allclose(piv,[0,-.43,0]) and np.allclose(P[-1],[0,.031,-.005]) and a==b
        assert not np.any(shift)
        kind='Missing calcaneus offset'; offset=heel
    elif id<20:
        assert np.allclose(piv,heel) and not np.any(shift) and a==b
        kind='Offset in subtalar joint';offset=np.zeros(3)
    else:
        assert np.allclose(piv,heel+mtp) and np.allclose(shift[a:b],heel) and not np.any(shift[:a]) and not np.any(shift[b:])
        kind='Offset in guides and MTP pivot';offset=np.zeros(3)
    # The survey always uses a prescribed chain. Check every pose against
    # the explicit subtalar translation, with subtalar neutral for toe routes.
    errors=[]
    for i,j in np.ndindex((5,5)):
        t1,t2=T[:,:,i,0],T[:,:,j,1]
        physical=(t1@t2@np.r_[P[-1],1])[:3]
        if id in (13,14):correct=(t1@t2@np.r_[P[-1]+heel,1])[:3]
        else:correct=(t1@np.r_[heel+(mtp if id>=20 else 0)+t2[:3,:3]@P[-1],1])[:3]
        errors.append(np.linalg.norm(physical-correct))
    np.testing.assert_allclose(errors,np.linalg.norm(offset),atol=1.e-10)
    return dict(site=site,version=side,frame_test=kind,poses=25,shift_x_mm=offset[0]*1000,shift_y_mm=offset[1]*1000,shift_z_mm=offset[2]*1000,max_endpoint_error_mm=max(errors)*1000,translated_guides=int(b-a),checked_points=' '.join(points))
def audit():
    ref=rows(OLD/'human_surfaces_5x5_grading_20261023.csv')
    versions=rows(K/'Sources/Table412/route_configurations.csv')
    redesign={r['site']:r for r in rows(BASE/'summary.csv')}
    model=osim.Model(str(MODEL));s=model.initSystem()
    setpose(model,s,['subtalar_angle_r','mtp_angle_r'],[0,0])
    heel=station(model,s,'calcn_r',[0,0,0],'talus_r')
    mtp=station(model,s,'toes_r',[0,0,0],'calcn_r')
    print('Calcaneus relative to talus and toes relative to calcaneus (mm)',1000*heel,1000*mtp)
    data=[];sources=[];feet=[]
    counts={(r['site'],r['side']):int(r['active_cells']) for r in rows(K/'Sources/canonical_replay.csv')}
    for id in range(1,28):
        sub=[r for r in ref if int(r['actuator_id'])==id];key=sub[0]
        a,b=key['primary_dof'],key['secondary_dof']
        ps,ss=[np.unique([float(r[k]) for r in sub]) for k in ['p_node_deg','s_node_deg']]
        H=np.full((5,5),np.nan);valid=np.zeros((5,5),bool)
        for r in sub:
            i,j=ps.searchsorted(float(r['p_node_deg'])),ss.searchsorted(float(r['s_node_deg']))
            H[i,j]=float(r['tau_h_Nm']);valid[i,j]=int(r['in_graded_domain'])
        assert np.isfinite(H).all()
        names=key['chosen_muscles'].split('+')
        mif=sum(model.getMuscles().get(m).getMaxIsometricForce() for m in names)
        assert abs(mif-float(key['fmax_sum_n']))<1e-4
        files=[x for x in versions if int(x['actuator_id'])==id]
        assert [f['side'] for f in files]==['baseline','optimized']
        site=files[0]['site'];col=[];usable=[]
        for f in files:
            obj=mat(K.parent/'BiPulley_surveys'/Path(f['mat_file']).name)
            slot=int(files[1]['grading_slot'])
            def reorder(t):return np.asarray(t) if slot==1 else np.asarray(t).T
            np.testing.assert_allclose(H,reorder(obj['tauHuman']),rtol=0,atol=1e-7,err_msg=site)
            assert np.array_equal(valid,reorder(obj['dom'])),site
            col.append(reorder(obj['g']['tauB']))
            ok=valid & (reorder(obj['g']['slack'])==0) & (reorder(obj['g']['infeas'])==0) & np.isfinite(col[-1])
            assert int(ok.sum())==counts[site,['original','updated'][len(usable)]]
            usable.append(ok)
            if 12<=id<=23:feet.append(footcheck(obj,id,f['side'],site,heel,mtp))
        dofs=[str(x) for x in obj['spec']['kin']['dofs']]
        assert a==dofs[slot-1]
        new=site in redesign and id!=1
        if new:
            rr=redesign[site];o=mat(BASE/Path(rr['result_file']).name)['result']
            np.testing.assert_allclose(H,reorder(o['target_Nm']),rtol=0,atol=1e-7)
            assert np.array_equal(valid,reorder(o['domain']))
            col.append(reorder(o['torque_Nm']))
            usable.append(valid & reorder(o['active']).astype(bool))
        else:
            col.append(col[1]);usable.append(usable[1])
        title={4:'Biceps femoris, long head',10:'Biceps femoris, short head',13:'Medial gastrocnemius',14:'Lateral gastrocnemius',16:'Tibialis anterior'}.get(id,f['muscle'].capitalize())
        sources.append(dict(id=id,site=site,muscle=title,OpenSim_targets=key['chosen_muscles'],target_Fmax_N=mif,legacy_sizing_N=f['fmax_N'],primary=a,secondary=b,robot_secondary_moves=int(b in dofs),graded_samples=int(valid.sum()),design='20 mm redesign' if new else 'archived survey',count=rr['parallel_20mm'] if new else f['nBPA'],diameter_mm=20 if new else f['diameter_saved_mm'],file=Path(rr['result_file'] if new else f['mat_file']).name))
        if id==27:sources[-1]['muscle']='Psoas'
        for i,j in np.ndindex((5,5)):
            data.append(dict(id=id,site=site,primary=a,secondary=b,p_deg=ps[i],s_deg=ss[j],graded=int(valid[i,j]),target_Nm=H[i,j],baseline_Nm=col[0][i,j],survey_optimized_Nm=col[1][i,j],comparison_Nm=col[2][i,j]))
            data[-1].update(baseline_usable=int(usable[0][i,j]),survey_usable=int(usable[1][i,j]),comparison_usable=int(usable[2][i,j]))
    write('targets.csv',sources);write('foot_frames.csv',feet);write('torque_surfaces.csv',data)
    record('Verified the domain, original attachment points, and archived valid pose counts against the 54 replay entries. Saved the usable torque masks.')
if __name__=='__main__':
    audit()
    gaits()
