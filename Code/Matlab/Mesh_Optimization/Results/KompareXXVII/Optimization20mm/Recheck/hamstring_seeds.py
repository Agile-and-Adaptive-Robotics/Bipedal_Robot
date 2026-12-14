"""Try rectangular racks for the unresolved group. Hold both adjacent seed locations fixed."""
from seed_bays import *
def trial():
    tic=time.monotonic();tag='repeat_' if '--verify' in sys.argv else ''
    T,trees,frames=prepare()
    q=np.arange(0,-121,-10);obs={}
    from vtkmodules.util.numpy_support import vtk_to_numpy
    for j in [12,0,6]:
        cloud=[]
        for body,(rot,t) in frames[j].items():
            cloud.append((vtk_to_numpy(trees[body][0].GetDataSet().GetPoints().GetData())-t)@rot)
        obs[j]=cKDTree(np.vstack(cloud))
    b=readjs0('semi')[1];r=b['radius_mm']*.001
    base=np.load(D/'seed_boxes.npz')
    held=[(base[k],readjs0(k)[2]['radius_mm']*.001) for k in ['cam','calf']]
    orig=np.load(D/'tentative_boxes.npz')['semi'][0].mean(axis=0);mid=orig.mean(0)
    L=b['L'];orig_dir=(orig[1]-orig[0])/L
    types=[];pairs=[];pitch=2*r+.003
    for align,axis in [('leg',np.array([0.,-1.,0.])),('original',orig_dir),
                       ('posterior',np.array([-.16,-1.,0.])),('lateral',np.array([0.,-1.,.18]))]:
        axis=axis/np.linalg.norm(axis)
        xaxis=np.cross([0.,0.,1.],axis);xaxis/=np.linalg.norm(xaxis)
        zaxis=np.cross(axis,xaxis)
        for width in [4,6,3]:
            h=12//width;grid=np.array([[ix-(width-1)/2,iz-(h-1)/2] for ix in range(width) for iz in range(h)])*pitch
            for th in range(0,180 if width!=3 else 90,15):
                a=np.deg2rad(th);rot=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])
                rows=grid@rot@np.stack([xaxis,zaxis])
                pairs.append((rows+mid)[:,None,:]+np.array([-.5,.5])[None,:,None]*L*axis)
                types.append((align,width,th))
    P=np.stack(pairs);count=0;checks=0;winner=None;history=[];survivors={12:0,0:0,6:0}
    # Translation and tilt are independent. The 100 mm limit applies at the center.
    for mm in range(10,101,10):
        for dy in (0,-20,20,-40,40):
            if abs(dy)>mm:continue
            for alpha in np.arange(0,91,15):
                rr=math.sqrt(mm**2-dy**2)
                delta=.001*np.array([-rr*np.cos(np.deg2rad(alpha)),dy,rr*np.sin(np.deg2rad(alpha))])
                V=P+delta;count+=len(V);ids=np.arange(len(V))
                for j,tree in obs.items():
                    if not len(ids):break
                    s=np.linspace(V[ids,:,0],V[ids,:,1],17,axis=2)
                    ids=ids[~np.isfinite(tree.query(s,distance_upper_bound=r+.001)[0]).any((1,2))]
                    survivors[j]+=len(ids)
                for kk in ids:
                    A=np.broadcast_to(V[kk],(len(q),12,2,3));gaps=[]
                    for B,r0 in held:
                        lhs=np.repeat(A.reshape(len(q),12,6),B.shape[1],axis=1)
                        rhs=np.tile(B.reshape(len(q),B.shape[1],6),(1,12,1))
                        gaps.append(distances(lhs.reshape(-1,6),rhs.reshape(-1,6)).min()-r-r0)
                    if min(gaps)<.003-1e-10:continue
                    checks+=1;gap,body=surfaces(A,r,trees,frames)
                    if gap<.001:continue
                    winner=dict(shift_mm=mm,dx_mm=delta[0]*1000,dy_mm=dy,dz_mm=delta[2]*1000,
                       alignment=types[kk][0],columns=types[kk][1],angle_deg=types[kk][2],
                       lower_surface_gap_mm=gap*1000,body=body,cam_gap_mm=gaps[0]*1000,calf_gap_mm=gaps[1]*1000)
                    allboxes={k:base[k] for k in base.files}
                    allboxes.update(semi=A,semi_lo=A.min(2)-r-.003,semi_hi=A.max(2)+r+.003)
                    np.savez_compressed(D/(tag+'three_banks.npz'),**allboxes)
                    break
                if winner:break
            if winner:break
        history.append(dict(offset_mm=mm,proposed_through_step=count,triangles_checked=checks,clear=bool(winner)))
        write(tag+'hamstring_search.csv',history)
        if winner or time.monotonic()-tic>46:break
    report=dict(proposals=count,checked=checks,first_clear=winner)
    (D/(tag+'hamstring_seed.json')).write_text(json.dumps(report,indent=2))
    print(report)
    print('Cumulative vertex survivors after -120, 0, -60 deg',survivors)
    if tag:
        assert json.loads((D/'hamstring_seed.json').read_text())==report
        if winner:
            with np.load(D/'three_banks.npz') as old:assert all(np.array_equal(old[k],a) for k,a in allboxes.items())
        print('Reorientation search matched in a fresh process.')
    with (D/'CHECKPOINT.md').open('a') as f:f.write(f"- {tag}Reoriented hamstring racks. {count} trials, {checks} surface checks. Clear seed found = {bool(winner)}. {time.monotonic()-tic:.1f} seconds.\n")
if __name__=='__main__':trial()
