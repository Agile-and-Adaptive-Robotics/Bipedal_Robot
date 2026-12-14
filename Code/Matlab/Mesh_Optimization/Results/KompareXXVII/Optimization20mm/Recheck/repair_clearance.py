"""Local simultaneous translations for the 26 provisional BPAs.
Solve in millimetres. The CAD and the actual finite-segment checks validate each pass.
"""
from seed_bays import *
from itertools import combinations
from scipy.optimize import linprog
def normals(a,b):
    u=a[:,1]-a[:,0];v=b[:,1]-b[:,0];w=a[:,0]-b[:,0]
    dot=lambda x,y:(x*y).sum(1)
    uu=dot(u,u);vv=dot(v,v);uv=dot(u,v);uw=dot(u,w);vw=dot(v,w)
    det=uu*vv-uv**2
    s=(uv*vw-vv*uw)/np.maximum(det,1.e-16);t=(uu*vw-uv*uw)/np.maximum(det,1.e-16)
    ok=(det>1.e-13*uu*vv)&(s>=0)&(s<=1)&(t>=0)&(t<=1)
    def line(x,y):return w+u*np.clip(np.broadcast_to(x,uu.shape),0,1)[:,None]-v*np.clip(np.broadcast_to(y,vv.shape),0,1)[:,None]
    V=np.stack([line(0,vw/vv),line(1,(uv+vw)/vv),line(-uw/uu,0),line((uv-uw)/uu,1),line(s*ok,t*ok)])
    return V[np.linalg.norm(V,axis=-1).argmin(0),np.arange(len(w))]
def solve():
    start=time.monotonic();tag='repeat_' if '--verify' in sys.argv else ''
    T,trees,frames=prepare(1);q=np.arange(0,-121,-1);old=np.load(D/'BPA_sweep.npz')
    keys=['cam','semi','calf'];P=np.concatenate([old[k] for k in keys],axis=1)*1000
    names=[k+str(i+1) for k in keys for i in range(old[k].shape[1])]
    n=len(names);fixed=n-old['calf'].shape[1];N=n*3
    assert n==26
    x=np.zeros((n,3));R=np.tile(np.eye(3),(len(q),n,1,1));R[:,fixed:]=T[:,None,:3,:3]
    ii,jj=np.array(list(combinations(range(n),2))).T
    count=0;stats=[]
    for iteration in range(5):
        B=P+(R@x[None,:,:,None])[:,:,:,0][:,:,None,:]
        gap=distances(B[:,ii].reshape(-1,6),B[:,jj].reshape(-1,6)).reshape(len(q),-1)-38
        witness=[];prev=set();surface=np.full((len(q),n),15.);A=[];rhs=[]
        def require(row,b):
            # Fix one separating plane and require the shifted geometry to clear it.
            A.append(row);rhs.append(b+row@x.ravel())
        for k,i in enumerate(ii):
            j=jj[k]
            if gap[:,k].min()>15:continue
            ids=np.where(gap[:,k]<15)[0]
            if j<fixed or i>=fixed:ids=ids[:1]
            vec=normals(B[ids,i],B[ids,j]);mag=np.linalg.norm(vec,axis=1)
            assert np.max(abs(mag-38-gap[ids,k]))<1e-5
            for mm,t in enumerate(ids):
                row=np.zeros((n,3));axis=vec[mm]/mag[mm]
                row[i]=axis@R[t,i];row[j]=-axis@R[t,j]
                require(row.ravel(),41.2-mag[mm])
        # Keep one copy of each rigid relative pose, irrespective of knee sampling.
        closest=[0.,0.,0.];cid=reference(0);sub=reference(0);dist2=reference(0.)
        for i in range(n):
            count_pts=math.ceil(np.linalg.norm(B[0,i,1]-B[0,i,0])/7.99)+1
            half_step=np.linalg.norm(B[0,i,1]-B[0,i,0])/(count_pts-1)/2
            threshold=math.hypot(20.25,half_step)
            for body,(tree,lo,hi) in trees.items():
                last={};dense=np.linspace(B[:,i,0],B[:,i,1],count_pts,axis=1)
                for j,frame in enumerate(frames):
                    rot,t=frame[body];p=(dense[j]@rot.T)*.001+t
                    key=tuple(np.round(p[[0,-1]].ravel(),7))
                    if key in last:
                        surface[j,i]=min(surface[j,i],last[key]);continue
                    inview=p[((p>lo-.034)&(p<hi+.034)).all(1)]
                    minimum=15.
                    for pt in inview:
                        if not tree.FindClosestPointWithinRadius(pt,.034,closest,cid,sub,dist2):continue
                        dr=math.sqrt(float(dist2))*1000
                        minimum=min(minimum,math.sqrt(max(0,dr*dr-half_step**2))-19)
                        if dr>27:continue
                        axis=(pt-np.array(closest))*1000/max(dr,1e-8)
                        row=np.zeros((n,3));row[i]=axis@rot@R[j,i]
                        require(row.ravel(),threshold-dr)
                    last[key]=minimum;surface[j,i]=min(surface[j,i],minimum)
        worst=gap.min(0);pairs=[dict(first=names[i],second=names[j],knee_deg=q[gap[:,k].argmin()],gap_mm=worst[k]) for k,(i,j) in enumerate(zip(ii,jj))]
        info=dict(iteration=iteration,worst_pair_mm=worst.min(),worst_surface_bound_mm=surface.min(),limited_pairs=int(sum(worst<3-1.e-6)),
                    max_shift_mm=np.linalg.norm(x,axis=1).max(),conditions=len(A))
        stats.append(info);print(info,flush=True)
        write(tag+'repair_steps.csv',stats)
        if gap.min()>=3.0-1.e-7 and surface.min()>=1.0-1.e-7:
            break
        if iteration==4 or time.monotonic()-start>45:raise RuntimeError('No verified translation yet')
        # Minimize the largest component plus a small cost for all absolute moves.
        Z=np.zeros((len(A),N+1))
        cons=np.vstack([np.column_stack([-np.stack(A),Z]),
                        np.column_stack([np.eye(N),-np.eye(N),np.zeros(N)]),
                        np.column_stack([-np.eye(N),-np.eye(N),np.zeros(N)]),
                        np.column_stack([np.zeros((N,N)),np.eye(N),-np.ones(N)])])
        b=np.r_[-np.array(rhs),np.zeros(3*N)]
        opt=linprog(np.r_[np.zeros(N),np.full(N,.025),1.],A_ub=cons,b_ub=b,
              bounds=[(-12,12)]*N+[(0,12)]*(N+1),method='highs')
        assert opt.success,opt.message
        x=opt.x[:N].reshape(n,3)
    stations=[];box=[];out={};idx=0;report=[]
    for key in keys:
        n0=old[key].shape[1];pts=B[:,idx:idx+n0]*.001
        out[key]=pts
        dist,body=surfaces(pts,.019,trees,frames,report=True)
        assert dist>=.001-1.e-9
        report.append(dict(group=key,count=n0,worst_gap_bound_mm=dist*1e3,body=body))
        local=pts[0] if key!='calf' else (pts[0]-T[0,:3,3])@T[0,:3,:3]
        for h,line in enumerate(local):
            r=dict(name=names[idx+h],frame='shank_r' if key=='calf' else 'thigh_r',min_surface_bound_mm=surface[:,idx+h].min())
            r.update(dict(zip(['ax_mm','ay_mm','az_mm','bx_mm','by_mm','bz_mm','shift_x_mm','shift_y_mm','shift_z_mm'],np.r_[line.ravel()*1000,x[idx+h]])))
            stations.append(r)
        for j,deg in enumerate(q):
            for h,line in enumerate(pts[j]):
                r=dict(knee_deg=deg,name=names[idx+h])
                r.update(dict(zip(['low_x','low_y','low_z','high_x','high_y','high_z'],np.r_[line.min(0)*1000-22,line.max(0)*1000+22])))
                box.append(r)
        idx+=n0
    for stem,rows in [('surface',report),('pairs',pairs),('mounts',stations),('boxes',box)]:
        write(tag+'repaired_'+stem+'.csv',rows)
    np.savez_compressed(D/(tag+'repaired.npz'),**out,knee_deg=q)
    if tag:
        with np.load(D/'repaired.npz') as old:assert all(np.array_equal(old[k],a) for k,a in out.items())
        for s in ['surface','pairs','mounts','boxes']:assert (D/('repeat_repaired_'+s+'.csv')).read_bytes()==(D/('repaired_'+s+'.csv')).read_bytes()
        print('All 26 BPA coordinates, 325 pair minima, surface checks and 3146 boxes exactly repeated.')
    with (D/'CHECKPOINT.md').open('a') as f:f.write(f"- {tag}Clearance correction for 26 BPAs at 38 mm over 121 poses. {iteration} updates in {time.monotonic()-start:.1f} s.\n")
if __name__=='__main__':solve()
