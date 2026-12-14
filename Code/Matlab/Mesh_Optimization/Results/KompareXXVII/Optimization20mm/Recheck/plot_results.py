"""Figures from the numerical outputs of the rerun."""
from check_results import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ink='#193746';blue='#0077BB';orange='#CC3311';teal='#008877';grey='#577380'
mpl.rcParams.update({'font.family':'Arial','font.size':11,'axes.titlesize':14,'axes.titleweight':'bold',
    'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':grey,'text.color':ink,'pdf.fonttype':42,
    'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,'axes.titlecolor':ink,'legend.frameon':False})
def save(fig,name,alt):
    for s in ['.pdf','.png']:fig.savefig(D/(name+s),dpi=150,facecolor='white')
    (D/(name+'_alt.txt')).write_text(alt+'\n',encoding='utf8')
    plt.close(fig)
def cam_plot():
    k=load('cam_results')['allK'][2];a=table('cam_G3.csv');station=table('station_sweep.csv')
    fig=plt.figure(figsize=(12.3,6.2))
    fig.text(.049,.934,'Vastus intermedius   /   cam-assisted knee extension',fontsize=20,weight='bold')
    fig.text(.049,.877,'Right AARL knee at 620 kPa. The cable leaves four of the six cam contacts as the knee straightens.',fontsize=12)
    axes=[fig.add_axes([.063+i*.292,.195,.254,.554]) for i in (0,1)]
    records=[]
    for i,(P,q) in enumerate(zip(k['P'],a['knee_deg'])):
        ids=np.r_[0,1,np.flatnonzero(k['active'][2:8,i])+2,8].astype(int)
        assert len(ids)==len(P)
        for id0,v in zip(ids,P):
            records.append(dict(knee_deg=q,point=int(id0+1),frame='thigh' if id0<5 else 'shank',anterior_mm=v[0]*1000,superior_mm=v[1]*1000))
    write('cam_contacts.csv',records)
    for ax,j in zip(axes,[0,-1]):
        pts=k['P'][j][:,:2]*1000;q=int(a['knee_deg'][j]);row=station[station['deg']==q][0]
        ax.set_title(f'{q}° knee   •   {len(pts)-3} contacts',pad=12)
        ax.plot(pts[:,0],pts[:,1],color=ink,lw=2,zorder=1)
        ax.scatter(*pts[1],c=teal,marker='s',s=65,zorder=3)
        ax.scatter(*pts[2:-1].T,c=orange,marker='o',s=51,zorder=3,edgecolor='white')
        cut=2+sum(k['active'][2:5,j])
        ax.scatter(*pts[int(cut)],c=blue,marker='*',s=185,zorder=4,edgecolor='white',lw=.7)
        ax.scatter(*pts[-1],c=ink,marker='D',s=52,zorder=3)
        ax.scatter(row['cad_x_mm'],row['cad_y_mm'],marker='+',s=92,c=grey,lw=1.7)
        ax.set(xlim=(-218,160),ylim=(-715,-275),xticks=[-200,-100,0,100],xlabel='Anterior position (mm)')
        ax.set_aspect('equal',adjustable='box');ax.grid(alpha=.14);ax.set_axisbelow(True)
    axes[0].set_ylabel('Superior position from hip (mm)')
    ax=fig.add_axes([.661,.205,.307,.535]);ax.set_title('Extension capacity',pad=13)
    for field,c,ls,mark,lab in [('robot_Nm',blue,'-','o','7 × 20 mm, 3:1 travel'),('target_Nm',orange,'--','s','Gait2392 target')]:
        ax.plot(a['knee_deg'],a[field],color=c,lw=2.3,ls=ls,marker=mark,ms=5,markevery=12,label=lab)
    ax.set(xlabel='Knee angle (°)',ylabel='Knee torque (N·m)',xticks=[-120,-90,-60,-30,0],ylim=(0,max(a['robot_Nm'])*1.25))
    ax.grid(alpha=.2);ax.legend(loc='upper right',fontsize=10)
    fig.legend(handles=[Line2D([],[],color=c,ls='',marker=mk,ms=ms,label=l) for c,mk,ms,l in
             [(teal,'s',8,'Femoral guide'),(orange,'o',8,'Cam contact'),(blue,'*',14,'First point on shank'),(ink,'D',7,'Tibial insertion'),(grey,'+',11,'Shank pin')]],
             loc='lower center',bbox_to_anchor=(.5,.018),ncol=5,columnspacing=2.0,handletextpad=.4)
    save(fig,'cam_path','Cam-assisted right vastus intermedius. The diagram starts near the fixed femoral guide. Six active contacts remain at −120 degrees and two at zero. The star marks the first contact attached to the shank. Calculated knee torque exceeds the individual OpenSim target at all 121 angles. This diagram shows the torque candidate before packaging.')
def gaps_plot():
    P=list(csv.DictReader((D/'pack_witnesses.csv').open()));A=table('installation_poses.csv')
    fig=plt.figure(figsize=(12.3,5.6))
    fig.text(.055,.93,'Two checks before reserving space for an actuator',fontsize=20,weight='bold')
    fig.text(.055,.862,'Left, BPAs at peak modeled inflation. Right, lumbar extension with bending and rotation held at zero.',fontsize=12)
    ax=fig.add_axes([.08,.17,.385,.555]);ax.set_title('BPA clearance to CAD vertices',pad=13)
    for k,c,marker,ls,l in [('cam',orange,'s','-','Vastus intermedius'),('semi',blue,'o','--','Hamstrings'),('calf',teal,'^','-.','Medial gastrocnemius')]:
        arr=np.array([[float(x['knee_deg']),float(x['gap_mm'])] for x in P if x['group']==k])
        ax.plot(*arr.T,color=c,marker=marker,lw=2,ls=ls,label=l,ms=5)
    ax.axhline(1,color=ink,lw=1.2);ax.text(-117,1.8,'Required gap of 1 mm',fontsize=10)
    ax.set(xlabel='Knee angle (°)',ylabel='Minimum gap (mm)',ylim=(-23,4.3),xticks=[-120,-90,-60,-30,0])
    ax.legend(ncol=2,loc='lower left',fontsize=10,columnspacing=1.1);ax.grid(alpha=.14)
    ax=fig.add_axes([.58,.17,.383,.555]);ax.set_title('Erector spinae extension capacity',pad=13)
    for i,f,c,marker,ls,l in [(1,'robot_E',blue,'o','-','Shorter BPAs'),(1,'human_E',ink,'s','--','Gait2392 target'),(2,'robot_E',orange,'^','-.','BPAs sized for full reach')]:
        q=A[(A['case_id']==i)&(A['bending_deg']==0)];ax.plot(q['extension_deg'],q[f],marker=marker,ms=5,ls=ls,color=c,lw=2,label=l)
    ax.set(xlabel='Lumbar extension (°)',ylabel='Extension torque (N·m)',xticks=np.arange(-20,16,5))
    ax.set_ylim(0,ax.get_ylim()[1]*1.35);ax.legend(loc='upper right',fontsize=10);ax.grid(alpha=.14)
    save(fig,'clearance_and_fit','The three original leg bundles intersect the conservative CAD BPA envelopes throughout the knee test. For the original lumbar rail the shorter BPAs meet the target under the compliant model. When sized to reach the maximum length without initial preload, the BPAs miss the target at zero bending.')
if __name__=='__main__':cam_plot();gaps_plot()
