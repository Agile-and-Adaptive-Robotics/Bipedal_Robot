"""Freeze the anterior bank. Try filling 2 individual bays and moving the calf as a unit."""
from seed_bays import *
from vtkmodules.util.numpy_support import vtk_to_numpy
def main():
    rng=np.random.default_rng(162);start=time.monotonic()
    tag='repeat_' if '--verify' in sys.argv else ''
    Q=np.arange(0,-121,-10);T,trees,frames=prepare()
    obs={}
    for j in [12,0,6]:
        cloud=[]
        for body,(rot,t) in frames[j].items():
            v=vtk_to_numpy(trees[body][0].GetDataSet().GetPoints().GetData())
            cloud.append((v-t)@rot)
        obs[j]=cKDTree(np.vstack(cloud))
    base=np.load(D/'seed_boxes.npz');prior=np.load(D/'tentative_boxes.npz')
    rc=readjs0('cam')[2]['radius_mm']*.001;rh=readjs0('semi')[1]['radius_mm']*.001
    rf=readjs0('calf')[2]['radius_mm']*.001
    front=base['cam'];h=np.load(D/'split_banks.npz')['hold_cam']
    out=dict(cam=front);rows=[]
    def pair(a,b,r1,r2):
        n=len(a);lhs=np.repeat(a.reshape(n,-1,6),b.shape[1],axis=1)
        rhs=np.tile(b.reshape(n,-1,6),(1,a.shape[1],1))
        return distances(lhs.reshape(-1,6),rhs.reshape(-1,6)).min()-r1-r2
    def valid(A,rad):
        for j,tree in obs.items():
            s=np.linspace(A[j,:,0],A[j,:,1],19,axis=1)
            if np.isfinite(tree.query(s,distance_upper_bound=rad+.001)[0]).any():return False
        return True
    def cloud_vectors(n):
        vv=rng.normal(size=(n,3));vv[:,1]*=.51
        return vv/np.linalg.norm(vv,axis=1)[:,None]*(.1*rng.random((n,1))**(1/3))
    ref=prior['semi'][0].mean(0);mid=ref.mean(0);L=np.linalg.norm(ref[1]-ref[0])
    # Allow separate holes on each support, with no common row for the final pair.
    n=18000;u=cloud_vectors(n);v=np.column_stack([rng.uniform(-.4,.4,n),-np.ones(n),rng.uniform(-.32,.32,n)])
    v/=np.linalg.norm(v,axis=1)[:,None]
    P=mid+u[:,None,:]+v[:,None,:]*L*np.array([-.5,.5])[None,:,None]
    retained=[];order=np.argsort(np.linalg.norm(u,axis=1))
    idx=order
    for j,tree in obs.items():
        s=np.linspace(P[idx,0],P[idx,1],24,axis=1)
        idx=idx[~np.isfinite(tree.query(s,distance_upper_bound=rh+.001)[0]).any(1)]
    for A0,rad in [(h,rh),(front,rc)]:
        if not len(idx):break
        count=A0.shape[1]
        g=distances(np.repeat(P[idx].reshape(-1,6),count,axis=0),np.tile(A0[0].reshape(-1,6),(len(idx),1)))
        idx=idx[(g.reshape(-1,count).min(1)>=rh+rad+.003-1.e-9)]
    for i in idx:
        A=np.broadcast_to(P[i],(13,1,2,3));gap,body=surfaces(A,rh,trees,frames)
        if gap<.001:continue
        for prev in retained:
            if pair(A[:1],prev[:1],rh,rh)>.003:
                h=np.concatenate([h,prev,A],axis=1);break
        if h.shape[1]==12:break
        retained.append(A)
        if len(retained)==100:break
    if h.shape[1]==10 and retained:h=np.concatenate([h,retained[0]],axis=1)
    out['semi']=h
    print('Additional lanes tested',n,'coarse survivors',len(idx),'placed in total',h.shape[1],flush=True)
    # Repack the calf relative to its original bay in the local shank frame.
    local=(prior['calf'][0]-T[0,:3,3])@T[0,:3,:3];c=local.mean((0,1))
    old=local.mean(0);length=np.linalg.norm(old[1]-old[0]);ax=(old[1]-old[0])/length
    shifts=cloud_vectors(8500)
    best=None;tried=0
    for j in np.argsort(np.linalg.norm(shifts,axis=1)):
        if time.monotonic()-start>44:break
        delta=shifts[j];d0=ax+rng.normal(0,.21,3);d0/=np.linalg.norm(d0)
        lateral=np.cross([0,0,1],d0);lateral/=np.linalg.norm(lateral);side=np.cross(d0,lateral)
        nr=int(rng.choice([3,4,5,6]));phi=rng.uniform(0,np.pi)
        coords=np.array([[i%nr-(min(11-i//nr*nr,nr)-1)/2,i//nr] for i in range(11)])
        lanes=(coords-coords.mean(0))@(np.array([[np.cos(phi),np.sin(phi)],[-np.sin(phi),np.cos(phi)]])@np.stack([lateral,side]))*(2*rf+.003)
        A0=c+delta+lanes[:,None,:]+np.array([-.5,.5])[None,:,None]*d0*length
        A=A0[None,:,:,:]@T[:,None,:3,:3].transpose(0,1,3,2)+T[:,None,None,:3,3];tried+=1
        if not valid(A,rf):continue
        if pair(A[-1:],h[-1:],rf,rh)<.003:continue
        gap1=pair(A,h,rf,rh);gap2=pair(A,front,rf,rc)
        if min(gap1,gap2)<.003:continue
        gap,body=surfaces(A,rf,trees,frames)
        if gap<.001:continue
        best=dict(center_shift_mm=np.linalg.norm(delta)*1000,shift_xyz_mm=(delta*1000).tolist(),width=nr,angle_deg=np.rad2deg(phi),
                  shank_axis=d0.tolist(),surface_lower_mm=gap*1e3,semi_gap_mm=gap1*1e3,cam_gap_mm=gap2*1e3)
        out['calf']=A;break
    single_count=0
    if best is None:
        # Stagger the calf in its own frame. Test the most flexed pose first.
        single_count=35000
        ctr=c+cloud_vectors(single_count)
        direction=ax+rng.normal(0,.24,(single_count,3))
        direction/=np.linalg.norm(direction,axis=1)[:,None]
        startP=ctr[:,None,:]+np.array([-.5,.5])[None,:,None]*length*direction[:,None,:]
        ids=np.arange(single_count)
        for jj in [12,0,6]:
            V=startP[ids]@T[jj,:3,:3].T+T[jj,:3,3]
            s=np.linspace(V[:,0],V[:,1],17,axis=1)
            ids=ids[~np.isfinite(obs[jj].query(s,distance_upper_bound=rf+.001)[0]).any(1)]
            for A0,rad in [(h,rh),(front,rc)]:
                if not len(ids):break
                V=startP[ids]@T[jj,:3,:3].T+T[jj,:3,3]
                nb=A0.shape[1]
                g=distances(np.repeat(V.reshape(-1,6),nb,axis=0),np.tile(A0[jj].reshape(-1,6),(len(V),1)))
                ids=ids[g.reshape(-1,nb).min(1)>=rad+rf+.003]
        print('Individual calf survivors',len(ids),flush=True)
        pool=[]
        for k in ids:
            A=startP[k][None,None,:,:]@T[:,None,:3,:3].transpose(0,1,3,2)+T[:,None,None,:3,3]
            if pair(A,h,rf,rh)<.003 or pair(A,front,rf,rc)<.003:continue
            gap,body=surfaces(A,rf,trees,frames)
            if gap>=.001:pool.append(A)
            if len(pool)>=350 or time.monotonic()-start>46:break
        if pool:
            V=np.array([a[0,0] for a in pool]).reshape(-1,6);sz=len(V)
            dist=distances(np.repeat(V,sz,axis=0),np.tile(V,(sz,1))).reshape(sz,sz)
            allowed=dist>=2*rf+.003
            winner=[]
            for rep in range(800):
                ids=np.arange(sz);take=[]
                while len(ids) and len(take)<11:
                    value=allowed[np.ix_(ids,ids)].sum(1)
                    if rep:value=value+rng.random(len(ids))*len(ids)*.2
                    i=ids[np.argmax(value)];take.append(i);ids=ids[allowed[i,ids]]
                if len(take)>len(winner):winner=take
                if len(winner)==11:break
            A=np.concatenate([pool[k] for k in winner],axis=1)
            out['calf']=A
            best=dict(individual_lanes=len(winner),pool=sz,semi_gap_mm=pair(A,h,rf,rh)*1e3,cam_gap_mm=pair(A,front,rf,rc)*1e3)
    summary=dict(hamstring_individual_tests=n,hamstrings_placed=h.shape[1],calf_tries=tried,individual_calf_trials=single_count,calf=best)
    print(summary,flush=True)
    for k,rad in [('cam',rc),('semi',rh),('calf',rf)]:
        if k not in out:continue
        A=out[k];out[k+'_lo']=A.min(2)-rad-.003;out[k+'_hi']=A.max(2)+rad+.003
        gap,body=surfaces(A,rad,trees,frames)
        assert gap>=.001
        rows.append(dict(group=k,count=A.shape[1],diameter_mm=rad*2000,surface_lower_mm=gap*1000,body=body))
    write(tag+'reopened_surfaces.csv',rows)
    np.savez_compressed(D/(tag+'reopened.npz'),knee_deg=Q,**out)
    (D/(tag+'reopened.json')).write_text(json.dumps(summary,indent=2))
    if tag:
        assert (D/'reopened.json').read_bytes()==(D/'repeat_reopened.json').read_bytes()
        with np.load(D/'reopened.npz') as old:assert all(np.array_equal(old[k],a) for k,a in out.items())
        print('Reopened boxes repeated exactly.')
    with (D/'CHECKPOINT.md').open('a') as f:f.write(f"- {tag}Reopened the calf after placing {h.shape[1]} hamstrings. Tested {tried} calf shifts, calf retained = {bool(best)}, {time.monotonic()-start:.1f} s.\n")
if __name__=='__main__':main()
