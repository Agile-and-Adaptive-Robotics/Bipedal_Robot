from run import *
def save(file,rows):
    with (here/file).open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
from scipy.spatial.transform import Rotation
def gaps(mask):
    ticks=np.flatnonzero(np.diff(np.r_[0,mask.astype(np.int8),0]))
    return (ticks[1::2]-ticks[::2])*DT
def audited(tag):
    cfg=json.loads((runs/(tag+'.json')).read_text())
    a=dict(np.load(runs/(tag+'.npz')))
    events=json.loads((here/('contact_'+tag+'.json')).read_text())
    mass=cfg['mass_kg'];W=cfg['W']
    m,d=build(False)
    # Recover the world transform from recorded orientations.
    pitch,roll,yaw=a['pitch_roll_yaw'].T
    up=np.c_[np.tan(pitch),-np.tan(roll),np.ones(len(pitch))]
    up/=np.linalg.norm(up,axis=1,keepdims=True)
    fore=np.c_[np.cos(yaw),np.sin(yaw),-np.cos(yaw)*np.tan(pitch)+np.sin(yaw)*np.tan(roll)]
    fore/=np.linalg.norm(fore,axis=1,keepdims=True)
    rot=np.stack([fore,up,np.cross(fore,up)],axis=2)
    quat=Rotation.from_matrix(rot).as_quat()[:,[3,0,1,2]]
    geoms=np.array([m.geom(k).id for k in sole+pads])
    half=m.geom_size[geoms]
    N=len(rot)
    stance_force=a['load'].reshape((-1,2,2)).sum(2)
    pos=np.empty((N,8,3));R=np.empty((N,8,3,3))
    for i in range(N):
        d.qpos[:3]=a['root'][i]
        d.qpos[3:7]=quat[i];d.qpos[-8:]=a['q'][i]
        mujoco.mj_fwdPosition(m,d)
        pos[i]=d.geom_xpos[geoms]
        R[i]=d.geom_xmat[geoms].reshape((8,3,3))
    assert np.max(abs(pos[:,4:,2]-a['zfoot']))<1e-8
    # Contact location estimate. Average the corners within 0.1 mm of the lowest corner of the lowest box.
    # Track the SAME local point one time step forward to separate sliding from foot rotation.
    corners=np.array(list(itertools.product([-1.,1.],repeat=3)))[None,:,:]*half[:,None,:]
    world=pos[:,:,None,:]+np.einsum('tijk,ink->tinj',R,corners)
    dz=world[:,:,:,2]
    dif=np.diff(world,axis=0)
    window=slice(1000,None)
    near=np.empty((N,2));speeds=[]
    for j,s in enumerate('LR'):
        ids=[2*j,2*j+1,2*j+4,2*j+5]
        low=dz[:,ids].min((1,2))
        near[:,j]=low
        mask=dz[:-1,ids]<low[:-1,None,None]+.0001
        speed=(mask[...,None]*dif[:,ids]).sum((1,2))/mask.sum((1,2))[:,None]/DT
        speeds.append(speed)
        for k,(b,t) in enumerate(zip(events[s]['touch'][:-1],events[s]['touch'][1:])):
            lo,hi=round(b/DT),round(t/DT)
            times=np.arange(lo,hi)
            stance=times[stance_force[times,j]>.05*W]
            x0=pos[lo,4+2*j,0]
            x1=pos[hi,4+2*j,0]
            stride.append(dict(trial=tag,side=s,index=k+1,landing_s=b,period_s=t-b,step_to_same_foot_m=x1-x0,trunk_m=a['root'][hi,0]-a['root'][lo,0],peak_clearance_mm=1000*max(low[times]),time_below_5pct_W_s=DT*(len(times)-len(stance)),estimated_slip_x_mm=sum(speed[stance,0])*DT*1000,estimated_abs_slip_x_mm=sum(abs(speed[stance,0]))*DT*1000))
    np.savez(here/(tag+'_geometry.npz'),clearance=near,centers=pos,contact_vxyz=np.stack(speeds,axis=1))
    info=dict(trial=tag,mean_vertical_fraction=cfg['mean_support'],max_vertical_fraction=a['guide'][window,2].max()/W,min_vertical_fraction=a['guide'][window,2].min()/W,
              mean_normal_force_fraction=stance_force[window].sum(1).mean()/W,
              peak_lateral_force_N=abs(a['guide'][window,1]).max(),peak_pitch_moment_Nm=abs(a['guide'][window,4]).max(),
              peak_roll_moment_Nm=abs(a['guide'][window,3]).max(),peak_yaw_moment_Nm=abs(a['guide'][window,5]).max(),
              peak_fore_aft_force_N=abs(a['guide'][window,0]).max(),other_ground_N=cfg['other_max'],
              progress_m=events['dx_after_2m'],min_1s_progress_m=float(np.diff(a['root'][1000::500,0]).min()),
              mean_unloading_s=np.mean(events['swings']),median_unloading_s=np.median(events['swings']),max_unloading_s=max(events['swings']),
              duty_L=events['duty'][0],duty_R=events['duty'][1],double=events['double'])
    for key,threshold in [('zero',.000001),('onepct',.01*W),('fivepct',.05*W)]:
        span=gaps(stance_force[window].max(1)<threshold)
        info[key+'_count']=len(span);info[key+'_longest_s']=span.max(initial=0.)
        info[key+'_total_s']=span.sum()
    summary.append(info)
    print(info)
    for field in ['step_to_same_foot_m','peak_clearance_mm','estimated_slip_x_mm','estimated_abs_slip_x_mm']:
        v=[p[field] for p in stride if p['trial']==tag]
        print(field,min(v),np.mean(v),max(v))
    check(f'{tag} pose and support audit, geometry from recorded coordinates only')
if __name__=='__main__':
    stride=[];summary=[]
    for k in ('full','zero_bias'):
        audited(k)
        save('ground_audit.csv',summary);save('stride.csv',stride)

