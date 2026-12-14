"""Cross sections of computed BPAs and right-side MJCF mesh triangles."""
from plot_results import *
from register import m,d,mj,knee_pose
from matplotlib.collections import LineCollection
from matplotlib.patches import Polygon,Patch
from fr_wholeLegPack import distances
def mesh_slice(y):
    knee_pose(m,d,'r',0.)
    root=d.body('thigh_r');R=root.xmat.reshape(3,3).T;parts=[]
    for i in np.flatnonzero(m.geom_type==mj.mjtGeom.mjGEOM_MESH):
        name=m.body(m.geom_bodyid[i]).name
        if not name.endswith('_r') and name!='pelvis':continue
        key=m.geom_dataid[i];v0=m.mesh_vertadr[key];f0=m.mesh_faceadr[key]
        V=m.mesh_vert[v0:v0+m.mesh_vertnum[key]]@(R@d.geom_xmat[i].reshape(3,3)).T+R@(d.geom_xpos[i]-root.xpos)
        V*=1000
        if y<V[:,1].min() or y>V[:,1].max():continue
        f=m.mesh_face[f0:f0+m.mesh_facenum[key]]
        A=V[f];B=A[:,[1,2,0]];mask=(A[:,:,1]<y)!=(B[:,:,1]<y)
        a=A[mask];b=B[mask]
        X=a+(b-a)*((y-a[:,1])/(b[:,1]-a[:,1]))[:,None]
        parts.append(X[:,[0,2]].reshape(-1,2,2))
    return np.concatenate(parts)
def ellipse(line):
    v=line[1]-line[0];v/=np.linalg.norm(v)
    t=np.linspace(0,2*np.pi,141)
    mat=np.eye(2)+np.outer(v[[0,2]],v[[0,2]])/v[1]**2
    return 19*np.column_stack([np.cos(t),np.sin(t)])@np.linalg.cholesky(mat).T
def main():
    B=np.load(D/'repaired.npz');P=np.load(D/'BPA_sweep.npz');q=B['knee_deg']
    fig=plt.figure(figsize=(13,6.4))
    fig.text(.043,.926,'Right leg   /   26 BPA positions tested',fontsize=21,weight='bold')
    fig.text(.043,.869,'At 0° knee angle, eight BPAs reach past the midline. A mirrored set overlaps in 15 places. Four calf BPAs remain unplaced.',fontsize=12)
    colors={'cam':blue,'semi':orange,'calf':teal}
    for i,(y,keys,title) in enumerate([(-220,['cam','semi'],'Thigh  •  220 mm below hip'),(-690,['calf'],'Shank  •  690 mm below hip')]):
        ax=fig.add_axes([.07+i*.311,.222,.266,.503])
        ax.set_aspect('equal',adjustable='box')
        ax.set_title(title,fontsize=13,pad=11)
        boundary=json.loads((D/'mirror_screen.json').read_text())['midplane_from_right_hip_mm'][2]
        ax.axhspan(-160,boundary,color='#F6F2E6',zorder=-10)
        ax.axhline(boundary,color='#665934',ls=':',lw=1.5,zorder=-3)
        for k in keys:
            for j,p in enumerate(B[k][0]*1000):
                c=p[0]+(p[1]-p[0])*(y-p[0,1])/(p[1,1]-p[0,1])
                assert min(p[:,1])<y<max(p[:,1])
                center=c[[0,2]]
                col=colors[k];ax.add_patch(Polygon(center+ellipse(p),ec=col,fc=mpl.colors.to_rgba(col,.13),lw=1.4,ls={'cam':'-','semi':'--','calf':'-'}[k]))
                ax.text(*center,{'cam':'V','semi':'H','calf':'G'}[k]+str(j+1),color=ink,ha='center',va='center',size=10,weight='bold')
        ax.add_collection(LineCollection(mesh_slice(y),color='#344955',lw=1.1))
        ax.set(xlim=(-194,186) if i==0 else (-212,122),ylim=(-153,127),xlabel='Anterior (mm)',xticks=[-150,-75,0,75,150] if i==0 else [-150,-75,0,75])
        if not i:ax.set_ylabel('Rightward (mm)')
        ax.set_axisbelow(True);ax.grid(alpha=.14)
    ax=fig.add_axes([.72,.239,.246,.462])
    ax.set_title('Gap between H5 and G1',pad=11,fontsize=13)
    rows=[]
    for A,c,ls,mk,lab in [(P,orange,'--','s','Before adjustment'),(B,blue,'-','o','After adjustment')]:
        g=distances(A['semi'][:,4].reshape(-1,6),A['calf'][:,0].reshape(-1,6))*1000-38
        rows.append(g)
        ax.plot(q[-14:],g[-14:],ls=ls,marker=mk,lw=2,ms=4.6,color=c,label=lab)
    ax.axhline(3,ls=':',color=ink,lw=1.6,label='3 mm allowance')
    ax.set(xlim=(-120.5,-106.5),xticks=[-120,-116,-112,-108],xlabel='Knee angle (°)',ylabel='BPA gap (mm)',ylim=(0,max(rows[1][-14:])*1.5))
    ax.legend(fontsize=10,loc='upper left');ax.grid(alpha=.14)
    np.savetxt(D/'H5_G1_gap.csv',np.column_stack([q,*rows]),delimiter=',',header='knee_deg,before_mm,after_mm',comments='')
    fig.legend(handles=[Patch(fc=mpl.colors.to_rgba(c,.14),ec=c,label=label) for c,label in [(blue,'V   Vastus intermedius'),(orange,'H   Hamstrings'),(teal,'G   Medial gastrocnemius')]]+
              [Line2D([],[],lw=1.4,color='#344955',label='AARL structure'),Line2D([],[],lw=1.7,ls=':',color='#665934',label='Body midline')],loc='lower center',bbox_to_anchor=(.5,.05),ncol=5,columnspacing=1.7)
    save(fig,'packaging','At neutral, 7 vastus intermedius and 12 hamstring BPAs surround the thigh. Seven of eleven medial gastrocnemius BPAs are on the shank. Eight BPAs extend into the region across the dotted midline. A mirrored layout has 15 overlapping right–left pairs. Repositioning the BPAs increased clearance between hamstring 5 and calf 1 at minus 115 degrees from 0.82 mm to 3.20 mm at 38 mm inflation. Mounts, cables, and pulleys are excluded.')
if __name__=='__main__':main()
