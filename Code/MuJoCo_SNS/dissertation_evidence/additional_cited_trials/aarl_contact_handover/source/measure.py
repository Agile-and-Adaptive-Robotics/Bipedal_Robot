from pathlib import Path
import numpy as np,json,mujoco
from scipy.signal import find_peaks
from scipy.spatial import ConvexHull
S=Path(r'D:\Users\Ben Bolen\CAD3DOF_20261102\contact_handover_20261103');base=S/'runs';names=sorted(p.stem for p in base.glob('*.json')if not p.name.endswith('.options.json'))
s=json.loads((base/'nominal_full5_tau10.json').read_text());m=mujoco.MjModel.from_xml_path(s['model_path']);d=mujoco.MjData(m);clouds=[[],[]];hulls={}
for g in range(m.ngeom):
    n=mujoco.mj_id2name(m,mujoco.mjtObj.mjOBJ_GEOM,g)or''
    if not n.startswith(('foot_r_','foot_l_')):continue
    mid=m.geom_dataid[g]
    if mid<0:continue
    if mid not in hulls:
        v=m.mesh_vert[m.mesh_vertadr[mid]:m.mesh_vertadr[mid]+m.mesh_vertnum[mid]];hulls[mid]=v[ConvexHull(v).vertices]
    clouds[0 if n.startswith('foot_r_')else 1].append((g,hulls[mid]))
def geometry(z,start=6.):
    gap=np.inf
    for q,t in zip(z['qpos'][::5],z['time'][::5]):
        if t<start:continue
        d.qpos[:]=q;mujoco.mj_kinematics(m,d);lo=[];hi=[]
        for records in clouds:
            vals=[vv@d.geom_xmat[g].reshape(3,3)[2]+d.geom_xpos[g,2]for g,vv in records];lo.append(min(x.min()for x in vals));hi.append(max(x.max()for x in vals))
        gap=min(gap,float(lo[0]-hi[1]))
    return float(gap)if np.isfinite(gap)else None
rows={}
for name in names:
    p=base/(name+'.json')
    if not p.exists():continue
    a=json.loads(p.read_text());z=np.load(p.with_suffix('.npz'));t=z['time'];evaluation_start=max(6.,float(a['run_options']['support_wean_start'])+float(a['run_options']['support_wean_duration']))if a['run_options'].get('support_cap_final')is not None else 6.;late=t>=evaluation_start
    window_available=bool(late.any())
    if not window_available:late=np.ones(len(t),bool)
    load=z['contact_loads'].sum(axis=2);ev=[];sw=[];period=[];cycles=[]
    for side in range(2):
        ok=late&(load[:,side]<7.36)&(z['mesh_clearance'][:,side]>.005)&(load[:,1-side]>15);ed=np.diff(np.r_[False,ok,False].astype(int));starts=np.flatnonzero(ed==1);ends=np.flatnonzero(ed==-1);ints=[(float(t[i]),float(t[j-1]))for i,j in zip(starts,ends)if t[j-1]-t[i]>=.08];sw.append(len(ints));ev.extend((x[0],side)for x in ints)
        r=z['rg'][late,2*side+1]-z['rg'][late,2*side];peaks,_=find_peaks(r,prominence=.5,distance=40);tt=t[late][peaks];cycles.append(len(peaks));period.append(float(np.median(np.diff(tt)))if len(tt)>1 else None)
    ev.sort();sequence=[]
    for _,side in ev:
        if not sequence or sequence[-1]!=side:sequence.append(side)
    gap=geometry(z,evaluation_start)if a['mode']=='step' else None
    row={'evaluation_window_available':window_available,'evaluation_start_s':evaluation_start,'failed':a['failed'],'duration_s':a['duration_simulated_s'],'wall_s':a['wall_s'],'mean_support_bw_evaluation_window':float(z['rig_force'][late,1].mean()/(75*9.81)),'mean_ground_N_evaluation_window':load[late].mean(axis=0).tolist(),'min_mesh_clearance_m_evaluation_window':z['mesh_clearance'][late].min(axis=0).tolist(),'max_mesh_clearance_m_evaluation_window':z['mesh_clearance'][late].max(axis=0).tolist(),'unloaded_clear_intervals':sw,'alternations':max(0,len(sequence)-1),'rhythm_cycles':cycles,'period_s':period,'knee_max_deg':np.rad2deg(z['knee_coordinate'].max(axis=0)).tolist(),'max_knee_every_step_deg':np.rad2deg(a['max_knee_every_physics_step_rad']).tolist(),'min_sampled_world_z_mesh_gap_m':gap,'forward_displacement_m':float(z['qpos'][-1,0]-z['qpos'][0,0]),'rig_horizontal_force_rms_N':np.sqrt(np.mean(z['rig_force'][late][:,[0,2]]**2,axis=0)).tolist(),'mean_abs_rig_torque_Nm':abs(z['rig_torque'][late]).mean(axis=0).tolist()}
    if not window_available:
        for field in ['mean_support_bw_evaluation_window','mean_ground_N_evaluation_window','min_mesh_clearance_m_evaluation_window','max_mesh_clearance_m_evaluation_window','period_s','min_sampled_world_z_mesh_gap_m','rig_horizontal_force_rms_N','mean_abs_rig_torque_Nm']:row[field]=None
        row['unloaded_clear_intervals']=[0,0];row['alternations']=0;row['rhythm_cycles']=[0,0]
    row['ground_step_gate']=bool(window_available and a['failed']is None and a['duration_simulated_s']>=a['requested_duration_s']-.01 and (t[-1]-evaluation_start)>=6 and min(sw)>=3 and row['alternations']>=5 and max(row['max_knee_every_step_deg'])<=-np.rad2deg(a['run_options']['knee_guard_margin']) and gap is not None and gap>=0)
    rows[name]=row
(S/'FINAL_CHECKS.json').write_text(json.dumps(rows,indent=2));print('Measured',len(rows),'completed traces')
