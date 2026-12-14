"""Compare retaining the two placements with reopening them for the hamstrings."""
from seed_bays import *
from vtkmodules.util.numpy_support import vtk_to_numpy
def compare():
    start=time.monotonic();tag='repeat_' if '--verify' in sys.argv else ''
    T,trees,frames=prepare()
    q=np.arange(0,-121,-10);obs={}
    for j in [12,0,6]:
        cloud=[]
        for body,(rot,t) in frames[j].items():
            v=vtk_to_numpy(trees[body][0].GetDataSet().GetPoints().GetData())
            cloud.append((v-t)@rot)
        obs[j]=cKDTree(np.vstack(cloud))
    b=readjs0('semi')[1];r=b['radius_mm']*.001
    base=np.load(D/'seed_boxes.npz')
    adjacent=[(base[k],readjs0(k)[2]['radius_mm']*.001) for k in ['cam','calf']]
    orig=np.load(D/'tentative_boxes.npz')['semi'][0].mean(axis=0);mid=orig.mean(0)
    L=b['L'];orig_dir=(orig[1]-orig[0])/L
    def gap(A,B):
        lhs=np.repeat(A.reshape(len(q),-1,6),B.shape[1],axis=1)
        rhs=np.tile(B.reshape(len(q),-1,6),(1,A.shape[1],1))
        return distances(lhs.reshape(-1,6),rhs.reshape(-1,6)).min()
    pitch=2*r+.003
    # Prefer 2 x 2 or single-row groups of four. Try pairs if needed.
    rows=[];out={};options=[];tests=0;new=0
    for size in (4,2):
        templates=[]
        for axis in [np.array([0.,-1.,0.]),orig_dir,
                  np.array([-.16,-1.,0.]),np.array([0.,-1.,.18])]:
            axis=axis/np.linalg.norm(axis)
            xaxis=np.cross([0.,0.,1.],axis);xaxis/=np.linalg.norm(xaxis)
            zaxis=np.cross(axis,xaxis)
            for width in ([2,4] if size==4 else [2]):
                h=size//width
                grid=np.array([[ix-(width-1)/2,iz-(h-1)/2] for ix in range(width) for iz in range(h)])*pitch
                for th in range(0,90 if width==h else 180,30):
                    a=np.deg2rad(th);rot=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])
                    lane=grid@rot@np.stack([xaxis,zaxis])
                    templates.append((lane+mid)[:,None,:]+np.array([-.5,.5])[None,:,None]*L*axis)
        P=np.stack(templates)
        for mm in range(20,101,10):
            if time.monotonic()-start>48:break
            candidates=[]
            for dy in [0,-20,20,-40,40]:
                if abs(dy)>=mm:continue
                for alpha in np.arange(0,91,15):
                    rr=math.sqrt(mm**2-dy**2)
                    delta=.001*np.array([-rr*np.cos(np.deg2rad(alpha)),dy,rr*np.sin(np.deg2rad(alpha))])
                    candidates.append(P+delta)
            V=np.concatenate(candidates);new+=len(V);ids=np.arange(len(V))
            for j,tree in obs.items():
                if not len(ids):break
                s=np.linspace(V[ids,:,0],V[ids,:,1],19,axis=2)
                ids=ids[~np.isfinite(tree.query(s,distance_upper_bound=r+.001)[0]).any((1,2))]
            keep=0;rank=[]
            for k in ids:
                A=np.broadcast_to(V[k],(len(q),size,2,3))
                g=[gap(A,B)-r-r0 for B,r0 in adjacent]
                rank.append((min(g),k,g))
            # Retain high-clearance poses and spread the rest across the fan.
            top=sorted(rank,reverse=True)[:2]
            extra=[rank[h] for h in np.linspace(0,len(rank)-1,min(8,len(rank)),dtype=int)]
            used=set()
            for _,k,g in top+extra:
                if k in used:continue
                used.add(k)
                A=np.broadcast_to(V[k],(len(q),size,2,3))
                if keep>=6:break
                tests+=1;dist,body=surfaces(A,r,trees,frames)
                if dist<.001:continue
                options.append((A.copy(),g,dist,mm));keep+=1
            print(size,mm,len(ids),keep,flush=True)
    # Pre-compute conflicts. The new BPAs are fixed in the same frame.
    n=len(options);inc=np.zeros((n,n),bool)
    for i,(A,*_) in enumerate(options):
        for j in range(i):
            B=options[j][0]
            lhs=np.repeat(A[0].reshape(-1,6),B.shape[1],axis=0)
            rhs=np.tile(B[0].reshape(-1,6),(A.shape[1],1))
            inc[i,j]=inc[j,i]=distances(lhs,rhs).min()<2*r+.003-1e-9
    for name,owners in [('hold_both',[0,1]),('hold_cam',[0]),('hold_calf',[1]),('reopen_both',[])]:
        eligible=[i for i,(_,g,_,_) in enumerate(options) if all(g[j]>=.003-1e-10 for j in owners)]
        best=[];total=0;visits=0
        def find(cands,picked,num):
            nonlocal best,total,visits
            visits+=1
            if num>total:best=picked;total=num
            if total>=12 or visits>=50000:return
            for idx,h in enumerate(cands):
                if num+4*(len(cands)-idx)<=total:break
                count=num+options[h][0].shape[1]
                if count>12:continue
                find([j for j in cands[idx+1:] if not inc[h,j]],picked+[h],count)
                if total>=12 or visits>=50000:return
        find(eligible,[],0)
        rows.append(dict(fixed=name,blocks=len(eligible),placed=total,of=12,visited=visits,
                         min_surface_mm=1000*min((options[i][2] for i in best),default=0),
                         max_offset_mm=max((options[i][3] for i in best),default=0),
                         block_ids=' '.join(str(i) for i in best)))
        if best:out[name]=np.concatenate([options[i][0] for i in best],axis=1)
        if best and name=='hold_both':
            out['lo']=out[name].min(2)-r-.003;out['hi']=out[name].max(2)+r+.003
        write(tag+'split_trials.csv',rows)
    print(f'{new} proposed blocks, {tests} surface checks. {n} retained. {time.monotonic()-start:.2f}s')
    write(tag+'block_library.csv',[dict(block=i,size=len(A[0]),shift_mm=mm,cam_gap_mm=g[0]*1000,calf_gap_mm=g[1]*1000,
            surface_mm=1000*dist) for i,(A,g,dist,mm) in enumerate(options)])
    np.savez_compressed(D/(tag+'blocks.npz'),**{f'block_{i}':A[0] for i,(A,*_) in enumerate(options)})
    np.savez_compressed(D/(tag+'split_banks.npz'),knee_deg=q,**out)
    if tag:
        assert (D/'split_trials.csv').read_bytes()==(D/'repeat_split_trials.csv').read_bytes()
        with np.load(D/'split_banks.npz') as old:assert all(np.array_equal(old[k],a) for k,a in out.items())
        print('Split block selection matched in a fresh process.')
    with (D/'CHECKPOINT.md').open('a') as f:f.write(f"- {tag}Split hamstrings. {new} blocks, {tests} surface checks, {n} retained. {time.monotonic()-start:.1f} seconds.\n")
if __name__=='__main__':compare()
