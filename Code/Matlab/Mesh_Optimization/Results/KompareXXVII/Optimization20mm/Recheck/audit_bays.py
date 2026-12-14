"""Verify the provisional BPA geometry between the search angles, at two diameters."""
from seed_bays import *
from itertools import combinations
def run():
    time0=time.monotonic();old=np.load(D/'reopened.npz')
    with np.load(D/'repeat_reopened.npz') as check:
        assert all(np.array_equal(old[k],check[k]) for k in old.files)
    T,trees,frames=prepare(1);q=np.arange(0,-121,-1);parts={};surfs=[];boxes=[];segs=[];names=[];rs=[]
    for name,index in [('cam',3),('semi',2),('calf',3)]:
        r=readjs0(name)[index-1]['radius_mm']*.001
        x=old[name][0]
        if name=='calf':x=(x-T[0,:3,3])@T[0,:3,:3]
        P=(x[None,...]@T[:,None,:3,:3].transpose(0,1,3,2)+T[:,None,None,:3,3]) if name=='calf' else np.broadcast_to(x,(len(q),*x.shape))
        assert np.allclose(old[name],P[::10],atol=1.e-8,rtol=0)
        parts[name]=P
        for j,row in enumerate(x):
            loc=dict(group=name,line=j+1,body='shank_r' if name=='calf' else 'thigh_r',peak_radius_mm=r*1000)
            loc.update(dict(zip(['ax_mm','ay_mm','az_mm','bx_mm','by_mm','bz_mm'],row.ravel()*1000)))
            segs.append(loc);names.append(name+str(j+1));rs.append(r)
        for i,deg in enumerate(q):
            dist,body=surfaces(P[i:i+1],r,trees,frames[i:i+1],report=True)
            surfs.append(dict(group=name,knee_deg=deg,limiting_body=body,gap_lower_mm=1000*dist,gap_at_38mm=1000*(dist+r)-19))
            for line,v in enumerate(P[i]):
                rec=dict(knee_deg=deg,group=name,line=line+1)
                for s,xyz in [('low',v.min(0)-r-.003),('high',v.max(0)+r+.003)]:
                    rec.update({s+'_'+k+'_mm':f'{x*1000:.6f}' for k,x in zip('xyz',xyz)})
                boxes.append(rec)
        w=[row for row in surfs if row['group']==name]
        print(min(w,key=lambda row: row['gap_lower_mm']),flush=True)
        write('surface_sweep.csv',surfs);write('BPA_stations.csv',segs);write('exclusion_boxes.csv',boxes)
    array=np.concatenate(list(parts.values()),axis=1)
    ii,jj=np.array(list(combinations(range(len(names)),2))).T
    g=distances(array[:,ii].reshape(-1,6),array[:,jj].reshape(-1,6)).reshape(len(q),len(ii))*1000
    rows=[]
    for h,(i,j) in enumerate(zip(ii,jj)):
        m=g[:,h].argmin()
        rows.append(dict(first=names[i],second=names[j],knee_deg=q[m],gap_mm=g[m,h]-(rs[i]+rs[j])*1000,gap_at_38mm=g[m,h]-38))
    write('closest_pairs.csv',rows)
    print(min(rows,key=lambda row:row['gap_mm']))
    for k in ['gap_mm','gap_at_38mm']:print(k,sum(r[k]<3-1.e-6 for r in rows),'pairs below 3 mm')
    print('Surface poses below 1mm by group',[(name,sum(r['gap_lower_mm']<1 for r in surfs if r['group']==name),sum(r['gap_at_38mm']<1 for r in surfs if r['group']==name)) for name in parts])
    np.savez_compressed(D/'BPA_sweep.npz',knee_deg=q,**parts)
    with (D/'CHECKPOINT.md').open('a') as f:f.write(f"- Checked the saved placements through {len(q)} poses and {len(rows)} pairs. Exported {len(boxes)} boxes in thigh coordinates. {time.monotonic()-time0:.1f} s.\n")
if __name__=='__main__':run()
