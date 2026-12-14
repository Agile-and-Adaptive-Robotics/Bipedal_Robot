"""A rejection test on Y7 CAD mesh vertices and inflated, straight BPA bays."""
from register import *
from scipy.spatial import cKDTree
from scipy.io import loadmat
from scipy.linalg import null_space
sys.path.insert(0,str(CAMP))
from fr_wholeLegPack import distances
import time
def write(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def build():
    poses=np.arange(0,-121,-10);seed=None
    transforms=[];obs={};labels={}
    for q in poses:
        seed=knee_pose(m,d,'r',np.deg2rad(q),seed)
        T,_=cad('ankle_sagittal_r');transforms.append(T)
        a=d.body('thigh_r');R=a.xmat.reshape(3,3).T
        # All rigid elements are evaluated for the same knee angle.
        cloud=[];label=[]
        for i in np.flatnonzero(m.geom_type==mj.mjtGeom.mjGEOM_MESH):
            body=m.body(m.geom_bodyid[i]).name
            if not body.endswith('_r') and body!='pelvis':continue
            j=m.geom_dataid[i];f=m.mesh_vertadr[j]
            v=m.mesh_vert[f:f+m.mesh_vertnum[j]]
            xyz=v@(R@d.geom_xmat[i].reshape(3,3)).T+R@(d.geom_xpos[i]-a.xpos)
            cloud.append(xyz)
            label.append((sum(map(len,cloud)),body,m.mesh(j).name))
        obs[q]=cKDTree(np.vstack(cloud))
        labels[q]=label
    return poses,np.stack(transforms),obs,labels
def main():
    start=time.monotonic();q,T,obs,labels=build();records=[];candidates={};witness=[]
    verify='--verify' in sys.argv
    stem='repeat_' if verify else ''
    for kind,g in [('cam',3),('calf',3),('semi',2)]:
        b=json.loads((D/(kind+'_summary.json')).read_text())[g-1]
        assert b['n']==b['both_n']
        v=np.array([b['first'],b['second']]);r=b['radius_mm']/1000
        n=b['count'];width=int(np.ceil(np.sqrt(n*2)))
        row=np.array([[j%width-(min(n-j//width*width,width)-1)/2,j//width] for j in range(n)])
        row=(row-row.mean(0))*(2*r+.003)
        a=(v[1]-v[0])/np.linalg.norm(v[1]-v[0])
        base=null_space(a[None,:]);ops=[]
        for theta in range(0,360,15):
            z=np.deg2rad(theta);rot=np.array([[np.cos(z),-np.sin(z)],[np.sin(z),np.cos(z)]])
            lines=v[None,:,:]+(row@rot@base.T)[:,None,:]
            # Allow for the full resting body, including a fitting at each end.
            lines[:,0]+=b['fit']*a
            lines[:,1]=lines[:,0]+a*b['L']
            if kind=='calf':
                lines=lines[None]@T[:,None,:3,:3].transpose(0,1,3,2)+T[:,None,None,:3,3]
            else:lines=np.tile(lines,(len(q),1,1,1))
            if theta==0:
                mid=lines.mean(1);neutral=np.linspace(*mid[0],120)
                depth=obs[0].query(neutral,distance_upper_bound=.2)[0].min()*1e3
            ops.append(dict(theta=theta,lines=lines,r=r,depth=depth,kind=kind))
        candidates[kind]=ops
    order=sorted(candidates,key=lambda k:candidates[k][0]['depth'])
    retained={};stats=[];track={}
    for name in order:
        opts=candidates[name];p=np.stack([x['lines'] for x in opts])
        r=opts[0]['r'];hits=np.zeros((len(opts),len(q),p.shape[2]))
        for j,ang in enumerate(q):
            # Any vertex closer to the axis than the radius is a witness.
            sample=np.linspace(p[:,j,:,0],p[:,j,:,1],35,axis=2)
            hits[:,j]=obs[ang].query(sample,distance_upper_bound=.16)[0].min(2)-r
        hits=np.minimum(hits,.14)
        for i,x in enumerate(opts):
            other=.14
            for y in retained.values():
                na=x['lines'].shape[1];nb=y['lines'].shape[1]
                ua=np.repeat(x['lines'].reshape(len(q),na,6),nb,axis=1)
                ub=np.tile(y['lines'].reshape(len(q),nb,6),(1,na,1))
                other=min(other,float(distances(ua.reshape(-1,6),ub.reshape(-1,6)).min()-x['r']-y['r']))
            index=np.unravel_index(np.argmin(hits[i]),hits[i].shape)
            worst=hits[i][index]
            score=np.minimum(hits[i]-.001,0).mean()+min(0,worst-.001)+min(0,other-.003)
            row=dict(group=name,order=order.index(name)+1,angle_deg=x['theta'],count=p.shape[2],diameter_mm=2*r*1000,
                     nearest_neutral_mm=x['depth'],worst_vertex_gap_mm=worst*1000,knee_deg=q[index[0]],
                     line=index[1]+1,affected_poses=int((hits[i].min(1)<.001).sum()),pair_gap_mm=other*1000 if retained else '',
                     score=float(score*1000),clear=bool(worst>=.001 and other>=.003))
            records.append(row);x['row']=row
        best=max(opts,key=lambda x:x['row']['score']);retained[name]=best
        print(name,best['row'],flush=True);stats.append(best['row'])
        # Include the 3 mm allowance on each tentative reservation.
        track[name]=best['lines']
        margin=r+.003
        track[name+'_lo']=best['lines'].min(axis=2)-margin
        track[name+'_hi']=best['lines'].max(axis=2)+margin
        write(stem+'pack_candidates.csv',records);write(stem+'pack_diagnostics.csv',stats)
        for j,ang in enumerate(q):
            sample=np.linspace(best['lines'][j,:,0],best['lines'][j,:,1],35,axis=1)
            gap,idx=obs[ang].query(sample)
            ii,jj=np.unravel_index(gap.argmin(),gap.shape)
            key=idx[ii,jj]
            _,body,mesh=next(rec for rec in labels[ang] if key<rec[0])
            witness.append(dict(group=name,knee_deg=ang,line=ii+1,body=body,mesh=mesh,
                gap_mm=1000*(gap[ii,jj]-r),**dict(zip(['x_mm','y_mm','z_mm'],obs[ang].data[key]*1000))))
    write(stem+'pack_witnesses.csv',witness)
    if verify:
        assert (D/'pack_candidates.csv').read_bytes()==(D/'repeat_pack_candidates.csv').read_bytes()
        with np.load(D/'tentative_boxes.npz') as prev:
            assert all(np.array_equal(prev[k],arr) for k,arr in track.items())
        print('All 72 orientation scores and all tentative boxes repeated exactly.')
    else:
        np.savez_compressed(D/'tentative_boxes.npz',knee_deg=q,**track)
    with (D/'CHECKPOINT.md').open('a') as f:f.write(f'- CAD BPA rejection test, 13 poses and 24 bundle angles per group, {time.monotonic()-start:.1f}s. Failed reservations stay provisional.\n')
if __name__=='__main__':main()
