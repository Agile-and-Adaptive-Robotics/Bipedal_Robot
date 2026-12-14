"""Find start locations for remote straight BPAs only, without changing the force results.
Reject on CAD vertices first, then bound clearance to the CAD triangle surfaces.
The unmodeled attachments and cable take-up still require a mechanical solve.
"""
from pack_screen import *
from vtkmodules.vtkCommonCore import vtkPoints,reference
from vtkmodules.vtkCommonDataModel import vtkPolyData,vtkCellArray,vtkStaticCellLocator
from vtkmodules.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
import math
def prepare(step=10):
    # One locator per rigid body. Transforms are from thigh into its local coordinates.
    data={};poses=np.arange(0,-121,-step);seed=None;trans=[];qmap=[]
    for j,ang in enumerate(poses):
        seed=knee_pose(m,d,'r',np.deg2rad(ang),seed)
        trans.append(cad('ankle_sagittal_r')[0]);base=d.body('thigh_r')
        if j==0:
            parts={}
            for h in np.flatnonzero(m.geom_type==mj.mjtGeom.mjGEOM_MESH):
                body=m.body(m.geom_bodyid[h]).name
                if not (body.endswith('_r') or body=='pelvis'):continue
                b=d.body(body);R=b.xmat.reshape(3,3).T
                k=m.geom_dataid[h];v0=m.mesh_vertadr[k];f0=m.mesh_faceadr[k]
                V=m.mesh_vert[v0:v0+m.mesh_vertnum[k]]@(R@d.geom_xmat[h].reshape(3,3)).T+R@(d.geom_xpos[h]-b.xpos)
                F=m.mesh_face[f0:f0+m.mesh_facenum[k]].astype(np.int64)
                parts.setdefault(body,[]).append((V,F))
            for body,geoms in parts.items():
                verts=[];faces=[];n=0
                for v,f in geoms:
                    verts.append(v);faces.append(f+n);n+=len(v)
                v=np.vstack(verts);f=np.vstack(faces)
                assert f.min()>=0 and f.max()<n
                pts=vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True))
                cells=vtkCellArray();cells.SetData(numpy_to_vtkIdTypeArray(np.arange(0,f.size+1,3,dtype=np.int64),deep=True),
                        numpy_to_vtkIdTypeArray(f.ravel(),deep=True))
                poly=vtkPolyData();poly.SetPoints(pts);poly.SetPolys(cells)
                tree=vtkStaticCellLocator();tree.SetDataSet(poly);tree.BuildLocator()
                data[body]=(tree,v.min(0),v.max(0))
        frame={}
        for body in data:
            b=d.body(body);R=b.xmat.reshape(3,3).T
            frame[body]=(R@base.xmat.reshape(3,3),R@(base.xpos-b.xpos))
        qmap.append(frame)
    return np.array(trans),data,qmap
def surfaces(P,r,trees,frames,report=False):
    # Use closest point on each triangle mesh. Spacing contributes a bounded error.
    # If D is the continuous closest distance and h the spacing, min sample
    # distance squared <= D^2 + (h/2)^2 by projecting onto the finite segment.
    # Projected endpoints are always sampled. Clearance is capped at 15 mm.
    half=0.004;length=np.linalg.norm(P[0,0,1]-P[0,0,0])
    n=math.ceil(length/(2*half))+1;half=length/(n-1)/2
    limit=math.hypot(r+.015,half);best=limit**2;bad=''
    nearest=[0.,0.,0.];cid=reference(0);sub=reference(0);dist=reference(0.)
    for j,frame in enumerate(frames):
        for body,(rot,t) in frame.items():
            tree,lo,hi=trees[body];p=P[j]@rot.T+t
            ok=np.all((p.max(1)>=lo-limit)&(p.min(1)<=hi+limit),axis=1)
            if not ok.any():continue
            pts=np.linspace(p[ok,0],p[ok,1],n).reshape(-1,3)
            pts=pts[((pts>=lo-limit)&(pts<=hi+limit)).all(1)]
            for pt in pts:
                if tree.FindClosestPointWithinRadius(pt,limit,nearest,cid,sub,dist) and float(dist)<best:
                    best=float(dist);bad=body
                    if not report and best<(r+.001)**2+half**2:return -1,bad
    return math.sqrt(max(0,best-half**2))-r,bad
def propose():
    start=time.monotonic();verify='--verify' in sys.argv
    prefix='repeat_' if verify else ''
    T,trees,frames=prepare()
    # Vertex rejection at the three most separated poses. Check every survivor
    # against triangle surfaces at all 13 poses before retaining it.
    held={};results=[];out={};prior=np.load(D/'tentative_boxes.npz')
    q=prior['knee_deg'];obs={}
    for j in [0,12,6]:
        cloud=[]
        for body,(rot,t) in frames[j].items():
            from vtkmodules.util.numpy_support import vtk_to_numpy
            cloud.append((vtk_to_numpy(trees[body][0].GetDataSet().GetPoints().GetData())-t)@rot)
        obs[j]=cKDTree(np.vstack(cloud))
    for kind,idx in [('cam',3),('semi',2),('calf',3)]:
        b=readjs0(kind)[idx-1];c=prior[kind].copy();r=b['radius_mm']*.001
        v=np.array(b['second'])-b['first'];v/=np.linalg.norm(v)
        # Three branches of the same trial shift: +x (or -x), +z, and the arc between.
        sign=1 if kind=='cam' else -1
        t=np.deg2rad(np.arange(0,91,15))
        delta=np.stack([sign*np.cos(t),np.zeros_like(t),np.sin(t)],axis=1)
        delta-=np.outer(delta@v,v);delta/=np.linalg.norm(delta,axis=1)[:,None]
        local=(c[0]-T[0,:3,3])@T[0,:3,:3] if kind=='calf' else c[0]
        axis=null_space(v[None,:]);u=local.mean(0)
        rows=(local[:,0]-u[0])@axis
        best=None;attempts=0;checked=0;stop=False
        for shift in range(10,101,10):
            if time.monotonic()-start>108:stop=True;break
            dirs=delta*shift*.001
            a=np.deg2rad(np.arange(0,180,15))
            R=np.array([[[np.cos(x),-np.sin(x)],[np.sin(x),np.cos(x)]] for x in a])
            channels=rows@R@axis.T
            line=u[None,None,None,:,:]+channels[None,:,:,None,:]+dirs[:,None,None,None,:]
            line=line.reshape(-1,c.shape[1],2,3);attempts+=len(line)
            if kind=='calf':
                line=(line[:,None]@T[None,:,None,:3,:3].transpose(0,1,2,4,3)+T[None,:,None,None,:3,3])
            else:line=np.broadcast_to(line[:,None],(len(line),len(q),*line.shape[1:]))
            ids=np.arange(len(line))
            for j,tree in obs.items():
                if not len(ids):break
                sample=np.linspace(line[ids,j,:,0],line[ids,j,:,1],19,axis=2)
                ids=ids[~np.isfinite(tree.query(sample,distance_upper_bound=r+.001)[0]).any((1,2))]
            for kk in ids:
                P=line[kk];other=.4;pair=''
                for name,(Q,r0) in held.items():
                    nP=P.shape[1];nQ=Q.shape[1]
                    A=np.repeat(P.reshape(len(q),nP,6),nQ,1);B=np.tile(Q.reshape(len(q),nQ,6),(1,nP,1))
                    gap=distances(A.reshape(-1,6),B.reshape(-1,6)).min()-r-r0
                    if gap<other:other=gap;pair=name
                if other<.003-1e-10:continue
                checked+=1;gap,body=surfaces(P,r,trees,frames)
                if gap<.001:continue
                di,ai=divmod(int(kk),len(a))
                best=dict(group=kind,tested=attempts,triangle_tests=checked,offset_mm=shift,
                       dx_mm=dirs[di,0]*1e3,dy_mm=dirs[di,1]*1e3,dz_mm=dirs[di,2]*1e3,
                       turn_from_diagnostic_deg=15*ai,lower_surface_gap_mm=gap*1e3,body=body,
                       other_bank=pair,other_gap_mm=other*1e3 if held else '',status='seed_only')
                held[kind]=(P.copy(),r);out[kind]=P.copy()
                out[kind+'_lo']=P.min(2)-r-.003;out[kind+'_hi']=P.max(2)+r+.003
                break
            if best:break
        if not best:best=dict(group=kind,tested=attempts,triangle_tests=checked,offset_mm='',
                      dx_mm='',dy_mm='',dz_mm='',turn_from_diagnostic_deg='',lower_surface_gap_mm='',body='',
                      other_bank='',other_gap_mm='',status='timeout' if stop else 'unresolved')
        results.append(best);print(best,flush=True)
        write(prefix+'seed_clearances.csv',results);np.savez_compressed(D/(prefix+'seed_boxes.npz'),knee_deg=q,**out)
        with (D/'CHECKPOINT.md').open('a') as f:f.write(f"- {prefix}{kind} BPA seed {best['status']}, {attempts} layouts screened, {time.monotonic()-start:.1f} s elapsed.\n")
    if verify:
        assert (D/'seed_clearances.csv').read_bytes()==(D/'repeat_seed_clearances.csv').read_bytes()
        with np.load(D/'seed_boxes.npz') as old:assert all(np.array_equal(old[k],a) for k,a in out.items())
        print('Seed results and box locations repeated exactly.')
def readjs0(k):return json.loads((D/(k+'_summary.json')).read_text())
if __name__=='__main__':propose()
