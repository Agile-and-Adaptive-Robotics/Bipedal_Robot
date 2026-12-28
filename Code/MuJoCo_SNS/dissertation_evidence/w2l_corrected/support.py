"""Offline pose and load audit. No integration or controller execution.
    D:/Anaconda/envs/myo/python.exe support.py [additional completed or attempted run tags]
"""
import csv,itertools,json,sys,hashlib
from pathlib import Path
import numpy as np
from scipy.ndimage import median_filter
from scipy.spatial.transform import Rotation
import mujoco as mj
here=Path(__file__).resolve().parent
prev=here.parent/'variant'
dt=.002
assert mj.__version__=='2.3.7'
assert (prev/'ground.xml').read_bytes()==(here/'ground.xml').read_bytes()
model=mj.MjModel.from_xml_path(str(here/'ground.xml'))
assert model.opt.timestep==dt
sole=[k+'_'+s for s in 'LR' for k in ('foot','toe')]
geoms=np.array([model.geom(k).id for k in sole+[n+'_contact' for n in sole]])
corners=np.array(list(itertools.product([-1.,1.],repeat=3)))[None,:,:]*model.geom_size[geoms,None,:]
DEFAULT='prior_full prior_zero_bias same_full same_zero_bias fit_full fit_zero fit_quarter fit_half fit_lift thresh_3_08 long_plane_thresh_3_08 long_free_thresh_3_08'.split()
ENDINGS='prior_stage5 same_stage5 fit_stage5 fit_pitch plane5'.split()
stats=[];strides=[];landings=[];cases=[]
def save(name,rows):
    if rows:
        temp=here/(name+'.tmp')
        with temp.open('w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        temp.replace(here/name)
def edges(on):
    d=np.diff(on.astype(np.int8))
    return np.flatnonzero(d>0)+1,np.flatnonzero(d<0)+1
def spans(mask):
    i,j=edges(np.r_[False,mask,False]); return (j-i)*dt
def peak_span(mask):
    return spans(mask).max(initial=0.)
def mean(a):
    return np.mean(a) if len(a) else None
def first(mask):
    return float(np.argmax(mask)*dt) if np.any(mask) else None
def peak20(force):
    return np.convolve(force,np.ones(10),'valid').max()*dt
def geometry(a):
    d=mj.MjData(model)
    pitch,roll,yaw=a['pitch_roll_yaw'].T
    top=np.c_[np.tan(pitch),-np.tan(roll),np.ones(len(pitch))]
    top/=np.linalg.norm(top,axis=1,keepdims=True)
    fore=np.c_[np.cos(yaw),np.sin(yaw),-np.cos(yaw)*np.tan(pitch)+np.sin(yaw)*np.tan(roll)]
    fore/=np.linalg.norm(fore,axis=1,keepdims=True)
    quat=Rotation.from_matrix(np.stack([fore,top,np.cross(fore,top)],axis=2)).as_quat()[:,[3,0,1,2]]
    n=len(pitch)
    pos=np.empty((n,8,3));R=np.empty((n,8,3,3))
    for i in range(n):
        d.qpos[:3]=a['root'][i]
        d.qpos[3:7]=quat[i]
        d.qpos[-8:]=a['q'][i]
        mj.mj_fwdPosition(model,d)
        pos[i]=d.geom_xpos[geoms]
        R[i]=d.geom_xmat[geoms].reshape((8,3,3))
    error=np.max(abs(pos[:,4:,2]-a['zfoot']))
    assert error<1e-8,error
    low=np.zeros((n,2));vel=np.empty((n-1,2,3))
    for j in range(2):
        ids=[2*j,2*j+1,2*j+4,2*j+5]
        w=pos[:,ids,None,:]+np.einsum('tijk,ink->tinj',R[:,ids],corners[ids])
        low[:,j]=w[:,:,:,2].min((1,2))
        sel=w[:-1,:,:,2]<low[:-1,j,None,None]+.0001
        vel[:,j]=(sel[...,None]*np.diff(w,axis=0)).sum((1,2))/sel.sum((1,2))[:,None]/dt
    return pos,low,vel,error
def audit(tag):
    old=tag.startswith('prior_')
    folder=prev if old else here
    name=tag.removeprefix('prior_')
    assert name==Path(name).name
    p=folder/'runs'/name
    cfg=json.loads(p.with_suffix('.json').read_text())
    assert cfg['settings']['stage'] in (4,5)
    path=p.with_suffix('.npz')
    with np.load(path,allow_pickle=False) as archive:
        a={k:archive[k] for k in ['q','root','pitch_roll_yaw','load','zfoot','guide','com','V','force','extra','dt']}
    assert float(a['dt'])==dt
    root=a['root'];N=len(root);W=cfg['W'];G=a['guide']
    loads=a['load'].reshape(N,2,2).sum(2)
    st=median_filter((loads>.05*W).astype(np.int8),size=(51,1)).astype(bool)
    tilt=np.degrees(a['pitch_roll_yaw'])
    rail='exact_plane' if cfg.get('planar') else 'soft_rail'
    case=dict(trial=tag,source=str(path),stage=cfg['settings']['stage'],constraint=rail,reason=cfg['reason'],elapsed_s=N*dt,finite=all(np.isfinite(x).all() for x in a.values()),
              initial_altitude_m=root[0,2],final_altitude_m=root[-1,2],lowest_altitude_m=root[:,2].min(),final_pitch_deg=tilt[-1,0],
              max_abs_pitch_deg=abs(tilt[:,0]).max(),first_load_L_s=first(loads[:,0]>1e-6),first_load_R_s=first(loads[:,1]>1e-6),
              first_5pct_L_s=first(loads[:,0]>.05*W),first_5pct_R_s=first(loads[:,1]>.05*W),
              peak_vertical_N=abs(G[:,2]).max(),peak_lateral_N=abs(G[:,1]).max(),peak_pitch_Nm=abs(G[:,4]).max(),peak_fore_aft_N=abs(G[:,0]).max(),
              peak_roll_Nm=abs(G[:,3]).max(),peak_yaw_Nm=abs(G[:,5]).max(),max_roll_deg=abs(tilt[:,1]).max(),max_yaw_deg=abs(tilt[:,2]).max(),
              lateral_range_mm=np.ptp(root[:,1])*1000,peak_total_normal_N=loads.sum(1).max(),peak_20ms_total_Ns=peak20(loads.sum(1)) if N>=10 else None)
    cases.append(case)
    if cfg['reason']!='completed' or not case['finite'] or N<1010 or abs(N*dt-cfg['settings']['dur'])>dt/2:
        print(tag,case['reason'],'excluded from completed-window measures')
        return
    pos,low,vel,error=geometry(a)
    np.savez(here/('support_geometry_'+tag+'.npz'),clearance=low,centers=pos,contact_vxyz=vel,filtered_stance=st,load_N=loads)
    window=slice(1000,None);x=root[window,0];Z=root[window,2];pitch=tilt[window,0];guide=G[window];sw=st[window];F=loads[window]
    info=dict(trial=tag,constraint=rail,stage=case['stage'],from_s=2.,to_s=N*dt,W_N=W,max_pad_z_error_m=error,
        mean_vertical_fraction=guide[:,2].mean()/W,max_vertical_fraction=guide[:,2].max()/W,min_vertical_fraction=guide[:,2].min()/W,
        mean_normal_force_fraction=F.sum(1).mean()/W,peak_lateral_force_N=abs(guide[:,1]).max(),peak_pitch_moment_Nm=abs(guide[:,4]).max(),
        peak_roll_moment_Nm=abs(guide[:,3]).max(),peak_yaw_moment_Nm=abs(guide[:,5]).max(),peak_fore_aft_force_N=abs(guide[:,0]).max(),
        other_ground_N=abs(a['extra'][window]).max(),progress_m=x[-1]-x[0],mean_speed_mps=(x[-1]-x[0])/((len(x)-1)*dt),
        min_1s_progress_m=(x[500:]-x[:-500]).min() if len(x)>500 else None,
        initial_altitude_m=root[0,2],min_altitude_m=Z.min(),mean_altitude_m=Z.mean(),max_altitude_m=Z.max(),trunk_excursion_mm=np.ptp(Z)*1000,
        min_pitch_deg=pitch.min(),mean_pitch_deg=pitch.mean(),max_pitch_deg=pitch.max(),max_abs_pitch_deg=abs(pitch).max(),
        peak_total_force_N=F.sum(1).max(),peak_20ms_total_Ns=peak20(F.sum(1)),
        duty_L=sw[:,0].mean(),duty_R=sw[:,1].mean(),single=(sw.sum(1)==1).mean(),double=(sw.sum(1)==2).mean(),no_support=(sw.sum(1)==0).mean())
    starts=[];gaps=[]
    ref=folder/('contact_'+name+'.json')
    ref=json.loads(ref.read_text()) if ref.is_file() else None
    for j,s in enumerate('LR'):
        touch,leave=edges(sw[:,j]);touch+=1000;leave+=1000
        if ref and s in ref and 'touch' in ref[s]:
            assert np.array_equal(np.round(np.array(ref[s]['touch'])/dt).astype(int),touch), (tag,s)
        starts.extend((int(i),s) for i in touch)
        rows=[];air=[]
        info['first_contact_'+s+'_s']=case['first_load_'+s+'_s']
        info['first_scored_'+s+'_s']=touch[0]*dt if len(touch) else None
        info['count_'+s]=len(touch);info['cycles_'+s]=max(0,len(touch)-1)
        info['period_'+s+'_s']=mean(np.diff(touch)*dt)
        info['single_'+s]=np.mean(sw[:,j]&~sw[:,1-j])
        info['peak_force_'+s+'_N']=F[:,j].max();info['peak_20ms_'+s+'_Ns']=peak20(F[:,j])
        for i,lo in enumerate(touch):
            end=leave[leave>lo];previous=leave[leave<lo]
            swing=(lo-previous[-1])*dt if len(previous) else None
            if swing is not None: air.append(swing)
            landings.append(dict(trial=tag,side=s,index=i+1,t_s=lo*dt,preceding_swing_s=swing,
              stance_s=(end[0]-lo)*dt if len(end) else None,stance_impulse_Ns=dt*loads[lo:end[0],j].sum() if len(end) else None,
              first_20ms_Ns=dt*loads[lo:lo+10,j].sum() if lo+10<=N else None,
              trunk_altitude_m=root[lo,2],pitch_deg=tilt[lo,0],heel_x_m=pos[lo,4+2*j,0],heel_minus_com_mm=1000*(pos[lo,4+2*j,0]-a['com'][lo,0])))
            if i+1>=len(touch):continue
            hi=touch[i+1];ids=np.arange(lo,hi);stance=ids[loads[ids,j]>.05*W];speed=vel[stance,j];unload=loads[ids,j]<=.05*W
            row=dict(trial=tag,side=s,index=i+1,landing_s=lo*dt,period_s=(hi-lo)*dt,
              step_to_same_foot_m=pos[hi,4+2*j,0]-pos[lo,4+2*j,0],trunk_m=root[hi,0]-root[lo,0],
              peak_clearance_mm=1000*max(low[ids,j]),time_below_5pct_W_s=dt*sum(unload),
              longest_clear_1mm_s=peak_span(unload&(low[ids,j]>.001)),longest_clear_5mm_s=peak_span(unload&(low[ids,j]>.005)),
              estimated_slip_x_mm=speed[:,0].sum()*dt*1000,estimated_abs_slip_x_mm=abs(speed[:,0]).sum()*dt*1000,
              estimated_abs_slip_xy_mm=np.linalg.norm(speed[:,:2],axis=1).sum()*dt*1000,
              peak_vertical_force_N=loads[ids,j].max(),stride_impulse_Ns=loads[ids,j].sum()*dt,
              peak_20ms_Ns=peak20(loads[ids,j]) if len(ids)>=10 else None)
            rows.append(row);strides.append(row)
        gaps.extend(air);info['mean_unloading_'+s+'_s']=mean(air)
        for k in ['peak_clearance_mm','estimated_abs_slip_x_mm','estimated_slip_x_mm','step_to_same_foot_m','longest_clear_5mm_s']:
            info['mean_'+s+'_'+k]=mean([r[k] for r in rows])
    seq=''.join(s for i,s in sorted(starts))
    info.update(sequence=seq,alternating=len(seq)>=2 and 'LL' not in seq and 'RR' not in seq and len(set(i for i,_ in starts))==len(starts),
        mean_unloading_s=mean(gaps),median_unloading_s=np.median(gaps) if gaps else None,max_unloading_s=max(gaps) if gaps else None)
    for key,threshold in [('zero',.000001),('onepct',.01*W),('fivepct',.05*W)]:
        duration=spans(F.max(1)<threshold)
        info[key+'_count']=len(duration);info[key+'_longest_s']=duration.max(initial=0.);info[key+'_total_s']=duration.sum()
    clear=low[window].min(1)>0.
    clean=(F.max(1)<1e-6)&clear
    for key,mask in [('clean_air',clean),('both_clear',clear)]:
        duration=spans(mask)
        info[key+'_count']=len(duration);info[key+'_longest_s']=duration.max(initial=0.);info[key+'_total_s']=duration.sum()
    for j,s in enumerate('LR'):
        info['max_penetration_'+s+'_mm']=max(0.,-1000*low[window,j].min())
    stats.append(info)
    print(tag,seq,'mean lift',round(info['mean_vertical_fraction'],4),'progress',round(info['progress_m'],3))
def report():
    save('ground_audit.csv',stats);save('stride.csv',strides);save('landings.csv',landings);save('support_cases.csv',cases)
    table=['| Trial | Constraint | Count L/R | Mean stride period L/R, s | Peak clearance L/R, mm | Slip L/R, mm | Single / double / neither, % | Mean lift, % | Pitch range, ° | Trunk height, m | Peak 20 ms impulse, N·s | Travel, m |',
           '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in stats:
        def pair(key,n):
            return '/'.join(format(r[key.replace('@',s)],'.'+str(n)+'f') if r[key.replace('@',s)] is not None else '—' for s in 'LR')
        table.append(f"| {r['trial']} | {r['constraint']} | {r['count_L']}/{r['count_R']} | {pair('period_@_s',3)} | {pair('mean_@_peak_clearance_mm',1)} | {pair('mean_@_estimated_abs_slip_x_mm',1)} | {100*r['single']:.1f}/{100*r['double']:.1f}/{100*r['no_support']:.1f} | {100*r['mean_vertical_fraction']:.1f} | {r['min_pitch_deg']:.1f} to {r['max_pitch_deg']:.1f} | {r['min_altitude_m']:.3f} to {r['max_altitude_m']:.3f} | {r['peak_20ms_total_Ns']:.2f} | {r['progress_m']:.3f} |")
    audit_table=['| Trial | First load L/R, ms | Complete strides L/R | Lowest peak clearance L/R, mm | Largest sole penetration L/R, mm | Force-free gaps | Clean air gaps | Longest clean air gap, ms | Peak summed force, N | Speed, m/s |',
                 '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in stats:
        def lr(fn,scale=1,places=1):
            vals=[fn(s) for s in 'LR']
            return '/'.join(format(scale*v,'.'+str(places)+'f') if v is not None else '—' for v in vals)
        initial=lr(lambda s:r['first_contact_'+s+'_s'],1000,0)
        minimum=lr(lambda s:min((q['peak_clearance_mm'] for q in strides if q['trial']==r['trial'] and q['side']==s),default=None))
        floor=lr(lambda s:r['max_penetration_'+s+'_mm'],places=2)
        audit_table.append(f"| {r['trial']} | {initial} | {r['cycles_L']}/{r['cycles_R']} | {minimum} | {floor} | {r['zero_count']} | {r['clean_air_count']} | {1000*r['clean_air_longest_s']:.0f} | {r['peak_total_force_N']:.1f} | {r['mean_speed_mps']:.3f} |")
    txt="""# Li walker support and contact audit

These results use recorded positions and forces only. The analysis starts at 2 s to separate initial settling. Each row refers to a completed trace. Completion alone establishes no walking result. The **prior** rows use the earlier 100-cell controller. **Soft rail** denotes lateral, roll, and yaw springs and damping. **Exact plane** denotes the constrained three-coordinate trunk. Separate vertical and pitch assistance appears in the force audit. Zero vertical bias can still leave a spring lifting the trunk.

""" + '\n'.join(table)+"""

## Landing and foot geometry

First load is measured from the start. All remaining entries refer to the scored interval. A force-free gap requires both feet below 0.000001 N in the raw data. A clean air gap also requires the entire geometry of both feet above the ground. Penetration is the largest depth of any sole, toe, or contact-pad corner below the modeled surface. It quantifies overlap in the compliant contact calculation. It remains a limitation of these trials. The lowest peak clearance is the smallest maximum clearance across that side's complete strides.

""" + '\n'.join(audit_table)+"""

The two long comparisons both retained an out-of-plane constraint. The exact plane permits fore-aft translation, vertical translation, and pitch while the rail uses corrective lateral force and roll and yaw moments. Zero recorded applied force in the planar case does not include reaction forces implied by its suppressed coordinates. The name “long_free” identifies the soft-rail run. Neither trial tests unconstrained balance in three dimensions.

## How to read the measurements

- **Counts and timing.** A foot carries load when its summed normal force exceeds 5% of body weight after a centered 51-sample median filter on that binary test. Counts use rising transitions inside the analysis window. These are loading events. Consecutive onsets on the same foot give the stride period. The first partial stance and last partial stride are excluded from complete-stride means. Each side is reported separately. Single, double, and neither refer to exactly one, two, or zero loaded feet. Brief unfiltered gaps are reported separately in the CSV.
- **Contact and altitude.** [All cases](support_cases.csv) lists initial contact above 0.000001 N, first unfiltered 5% loading, initial and final trunk heights, and full-trial peak forces and moments. [Landings](landings.csv) lists each scored onset, preceding unloaded interval, subsequent complete stance, and trunk pose. Height is the root origin above the ground. Positive pitch denotes forward lean. Travel uses the change in root position during the analysis window.
- **Clearance and slip.** [Stride data](stride.csv) use the lowest corner across the foot, toe, and both contact pads. Each summary clearance is the mean of the stride peaks on that side. Estimated fore-aft slip follows the same near-ground local corners one step forward, averaging the motion of corners within 0.1 mm of the lowest one. The table gives mean accumulated absolute fore-aft displacement during loading above 5% of weight before filtering. This is a geometric proxy sensitive to rotation, contact deformation, and sampling. Signed displacement and horizontal path length are separate columns. The inherited field step_to_same_foot_m is the heel-pad center's stride displacement.
- **Impulse.** Peak 20 ms impulse is the greatest sliding sum of the two feet's normal forces over ten 2 ms samples, multiplied by 0.002 s. It includes body weight. Per-foot peak values, full-stance impulses, initial contact impulses, and peak force are separate. The 20 ms window is a reporting choice. The guide is excluded from ground impulse.
- **Verification.** [Ground audit](ground_audit.csv) includes the discrepancy between reconstructed pad heights and recorded heights, checked below 0.00000001 m. Ground geometry is identical between versions. The reconstruction uses the saved world pose for either root implementation. Failed or nonfinite trials are retained in the case ledger and excluded from the completed-trace table. No time stepping or controller simulation is performed.

[Analysis script](support.py) reads the saved runs. Pass additional trial names on its command line to include them with the default comparisons.
"""
    temp=here/'SUPPORT.md.tmp'
    temp.write_text(txt,encoding='utf8');temp.replace(here/'SUPPORT.md')
if __name__=='__main__':
    for tag in dict.fromkeys(DEFAULT+sys.argv[1:]+ENDINGS):
        audit(tag)
        report()
