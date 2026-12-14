"""Project posed OpenSim bones and body-local centerlines and audit the joint signs."""
from paths import *
from functools import lru_cache
import sys,xml.etree.ElementTree as ET
sys.path.insert(0,str(CAMP))
from fr_plotPilotAnatomy import mesh_data
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from scipy.io import loadmat
from matplotlib import patheffects
mpl.rcParams.update({'font.family':'Arial','font.size':11,'axes.spines.top':False,'axes.spines.right':False,
  'axes.labelcolor':'#173341','axes.titlecolor':'#173341','text.color':'#173341','axes.edgecolor':'#9daab0',
  'xtick.color':'#405963','ytick.color':'#405963','figure.facecolor':'white','pdf.fonttype':42})
blue='#0072ac';red='#cb4811';teal='#007763';gray='#435361';pink='#96487e'
pfile=HERE/'path_comparison.osim'
m=osim.Model(str(pfile));s=m.initSystem();xml=ET.parse(pfile)
sets=json.loads((HERE/'paths.json').read_text())
a1,a2='knee_angle_r','ankle_angle_r'
def pose(angles=(0,0,0),k=0,a=0):
    setpose(m,s,names+[a1,a2],list(angles)+[k,a])
def X(b,ref):
    org=station(m,s,b,[0.,0.,0.],ref)
    return np.array([station(m,s,b,t,ref)-org for t in np.eye(3)]),org
def points(key,ref):
    pts=np.array([station(m,s,b,loc,ref) for b,loc in sets[key]])
    force=osim.PathActuator.safeDownCast(m.getForceSet().get(key))
    assert abs(np.linalg.norm(np.diff(pts,axis=0),axis=1).sum()-force.getLength(s))<1e-8
    return pts
@lru_cache(None)
def triangles(b):
    tri=[]
    for shape in xml.findall(f".//Body[@name='{b}']/attached_geometry/Mesh"):
        fname=shape.findtext('mesh_file')
        if fname in ['hat_skull.vtp','hat_jaw.vtp']:continue
        vertices,idx=mesh_data(GEOM/fname)
        tri.append((vertices*np.fromstring(shape.findtext('scale_factors'),sep=' '))[idx])
    return np.vstack(tri)
def draw(ax,bones,ref,angle,keys,limits=None,extra=None):
    # Horizontal screen direction in the anatomical x,z plane.
    a=np.deg2rad(angle);rot=np.array([[np.cos(a),0,-np.sin(a)],[0,1,0],[np.sin(a),0,np.cos(a)]])
    combined=[]
    for b in bones:
        R,o=X(b,ref);combined.append((triangles(b)@R+o)@rot)
    t=np.concatenate(combined)
    if limits:
        x,y=limits;t=t[(t[:,:,1].max(1)>y[0])&(t[:,:,1].min(1)<y[1])]
        ax.set(xlim=x,ylim=y)
    t=t[t[:,:,2].mean(1).argsort()]
    norm=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);norm/=np.maximum(np.linalg.norm(norm,axis=1,keepdims=True),1e-10)
    shade=abs(norm@np.array([-.42,.64,.62]))
    colors=np.clip([.644,.693,.733]+.274*shade[:,None],0,1)
    ax.add_collection(PolyCollection(t[:,:,:2],facecolors=colors,edgecolors='none',antialiaseds=False,rasterized=True))
    for key in keys:
        p=points(key,ref)@rot
        col=red if key.startswith('optimized') else blue
        mark='o' if col==red else 's';ls='-' if col==red else '--'
        ax.plot(*p[:,:2].T,ls=ls,color=col,lw=2.35,marker=mark,ms=5.2,mec='white',mew=.8,
            path_effects=[patheffects.Stroke(linewidth=4.4,foreground='white'),patheffects.Normal()])
    if extra is not None:
        for pt,label in extra:
            q=pt@rot;ax.scatter(*q[:2],s=40,marker='+',color='#243a41',zorder=6)
            ax.annotate(label,q[:2],xytext=(5,-9),textcoords='offset points',fontsize=9,zorder=7)
    ax.set_aspect('equal');ax.set_axis_off()
def legend(fig,y=.905):
    fig.legend(handles=[Line2D([0],[0],ls='--',color=blue,lw=2.3,marker='s',label='Starting path'),
                        Line2D([0],[0],ls='-',color=red,lw=2.3,marker='o',label='Optimized path')],
        loc='center',bbox_to_anchor=(.50,y),ncol=2,frameon=False,handlelength=3)
def export(fig,n):
    fig.savefig(HERE/(n+'.png'),dpi=155);fig.savefig(HERE/(n+'.pdf'),dpi=160);plt.close(fig)
def pathkeys(site):return ['start_'+site,'optimized_'+site]
def lumbar():
    fig=plt.figure(figsize=(12,7.55))
    fig.text(.04,.941,'Right erector spinae   /   two-axis check',fontsize=20,weight='bold')
    fig.text(.04,.899,'Gait2392 posterior view   •   axial rotation held at 0°   •   paths drawn over the bones',fontsize=11)
    fig.legend(handles=[Line2D([0],[0],ls='--',color=blue,lw=2.3,marker='s',label='Stock OpenSim'),
                        Line2D([0],[0],color=red,lw=2.3,marker='o',label='Optimized')],
        loc='center right',bbox_to_anchor=(.98,.925),ncol=2,frameon=False)
    for j,(e,b,lab) in enumerate([(-20,-15,'Longest'),(0,0,'Neutral'),(15,15,'Shortest')]):
        pose((e,b,0));ax=fig.add_axes([.04+.312*j,.502,.293,.308])
        draw(ax,['pelvis','torso'],'pelvis',90,pathkeys('ercspn_r'),((-.195,.195),(-.042,.254)))
        length=1000*np.linalg.norm(np.diff(points('optimized_ercspn_r','pelvis'),axis=0))
        fig.text(.188+.312*j,.845,f'{lab}   {length:.2f} mm',fontsize=13,ha='center',weight='bold')
        fig.text(.188+.312*j,.814,f'Extension {e:+d}°     Bending {b:+d}°',ha='center')
    t=np.genfromtxt(HERE/'lumbar_2d.csv',delimiter=',',names=True)
    w=np.where(np.isin(t['E'],[-20,15]),.5,1)*np.where(abs(t['B'])==15,.5,1)
    for j,(field,heading) in enumerate([('active','Active force'),('met_E','Extension target met'),('met_B','Bending target met')]):
        ax=fig.add_axes([.079+.315*j,.132,.251,.28])
        mask=np.where(t['active']==0,0,np.where(t[field],2,1))
        frac=np.average(t[field],weights=w)
        ax.set_title(f'{heading}    {frac:.2%}',fontsize=12,weight='bold',pad=9)
        ax.pcolormesh(np.arange(-20,15.1,.5),np.arange(-15,15.1,.5),mask.reshape(71,61).T,
            cmap=ListedColormap(['#dedfe0','#e8ab59',teal]),vmin=0,vmax=2,shading='nearest',rasterized=True)
        ax.set(xticks=[-20,-10,0,10,15],yticks=[-15,-10,-5,0,5,10,15],xlim=(-20,15),ylim=(-15,15),xlabel='Lumbar extension (°)')
        if not j:ax.set_ylabel('Lumbar bending (°)')
        ax.axhline(0,ls='--',lw=1,color='white');ax.scatter([0],[0],s=25,ec='white',fc=gray,zorder=3)
    fig.legend(handles=[Patch(color=teal,label='Criterion met'),Patch(color='#e8ab59',label='Active, below torque target'),Patch(color='#dedfe0',label='No active force'),Line2D([0],[0],ls='--',color=gray,label='Bending at 0°')],loc='center',bbox_to_anchor=(.5,.028),ncol=4,frameon=False,fontsize=10)
    export(fig,'lumbar')
def audit():
    values=[];tab=[]
    for site in ['med_gas_r','vas_int_r']:
        med=site.startswith('med')
        v=fetch(site);axes2=[np.linspace(-120,10,5),np.linspace(-50,20,5) if med else [0]]
        for i,k in enumerate(axes2[0]):
            for j,a in enumerate(axes2[1]):
                pose(k=k,a=a)
                for coord in ([a1,a2] if med else [a1]):
                    f=lambda key:1000*osim.PathActuator.safeDownCast(m.getForceSet().get(key)).computeMomentArm(s,m.getCoordinateSet().get(coord))
                    rec=dict(site=site,knee_deg=k,ankle_deg=a,dof=coord,stock_mm=f(site),start_on_anatomy_mm=f('start_'+site),
                        optimized_on_anatomy_mm=f('optimized_'+site),start_survey_mm='',optimized_survey_mm='',target_Nm='')
                    if (med and coord==a2) or not med:
                        rec.update(start_survey_mm=v['start_geom_mm'][i][j],optimized_survey_mm=v['geometry_mm'][i][j],target_Nm=v['target_Nm'][i][j])
                    if med:
                        rec.update(start_on_talus_mm=f('start_ankle_frame_'+site),optimized_on_talus_mm=f('optimized_ankle_frame_'+site))
                    else:rec.update(start_on_talus_mm='',optimized_on_talus_mm='')
                    values.append(rec)
    save('moment_arms.csv',values)
    for (site,coord) in [('med_gas_r',a2),('med_gas_r',a1),('vas_int_r',a1)]:
        data=[d for d in values if d['site']==site and d['dof']==coord]
        for key in [f for f in data[0] if f.endswith('_mm') and data[0][f]!='']:
            y=np.array([r[key] for r in data]).reshape((5,-1))
            w=np.ones_like(y);w[[0,-1],:]*=.5
            if w.shape[1]>1:w[:,[0,-1]]*=.5
            tab.append(dict(muscle=site,coordinate=coord,route=key,mean_mm=np.average(y,weights=w),min_mm=y.min(),max_mm=y.max(),negative_count=np.sum(y<0),samples=y.size))
    save('moment_summary.csv',tab)
    return values
def compare(values):
    fig=plt.figure(figsize=(12,7.3));fig.text(.042,.94,'Where the sign changes   /   right leg',weight='bold',fontsize=19)
    fig.text(.042,.898,'OpenSim geometry at neutral. Curves show signed joint moment arms. Negative ankle values indicate plantarflexion.',fontsize=11)
    keys=pathkeys('med_gas_r')
    pose()
    for j,kk in enumerate([pathkeys('ankle_frame_med_gas_r'),keys]):
        ax=fig.add_axes([.037+.232*j,.486,.205,.293])
        draw(ax,['tibia_r','talus_r','calcn_r','toes_r'],'talus_r',0,kk,((-.125,.097),(-.095,.137)),
             [(np.zeros(3),'Ankle')])
        fig.text(.141+.232*j,.82,['Survey origin','Heel origin'][j],ha='center',weight='bold',fontsize=13)
        fig.text(.141+.232*j,.792,['Talus frame','Calcaneus frame'][j],ha='center',fontsize=10)
    ax=fig.add_axes([.565,.555,.396,.25]);ds=[d for d in values if d['dof']==a2]
    for key,col,ls,label in [('start_survey_mm',blue,'--','Survey start'),('optimized_survey_mm',red,'-','Survey optimized'),('start_on_anatomy_mm',pink,'-.','Heel frame start'),('stock_mm',gray,':','Stock muscle')]:
        y=np.array([r[key] for r in ds]).reshape(5,5)
        ax.plot(np.linspace(-50,20,5),y[3,:],ls=ls,lw=2.5,color=col,label=label,marker='s' if col==blue else 'o',ms=4.2)
    ax.axhline(0,color='#758287',lw=1);ax.set(xlabel='Ankle angle (°)',ylabel='Moment arm (mm)',xticks=[-50,-32.5,-15,2.5,20])
    ax.set_title('Medial gastrocnemius at −22.5° knee angle',fontsize=12,weight='bold')
    ax.legend(fontsize=9,ncol=2,frameon=False,loc='upper center',bbox_to_anchor=(.48,-.29))
    for j,angle in enumerate([-120,0]):
        pose(k=angle)
        ax=fig.add_axes([.037+.232*j,.088,.205,.279])
        draw(ax,['femur_r','tibia_r'],'femur_r',0,pathkeys('vas_int_r'),((-.195,.139),(-.565,-.286)))
        fig.text(.14+.232*j,.387,f'Knee at {angle}°',ha='center',weight='bold',fontsize=12)
    ax=fig.add_axes([.565,.126,.396,.24]);ds=[d for d in values if d['site']=='vas_int_r']
    for key,col,ls,lab in [('start_survey_mm',blue,'--','Survey start'),('optimized_survey_mm',red,'-','Survey optimized'),('stock_mm',gray,':','Stock muscle')]:
        ax.plot([r['knee_deg'] for r in ds],[r[key] for r in ds],ls=ls,color=col,lw=2.5,marker='s' if col==blue else 'o',ms=4.5,label=lab)
    ax.axhline(0,color='#758287',lw=1);ax.set(xlabel='Knee angle (°)',ylabel='Moment arm (mm)',xticks=[-120,-87.5,-55,-22.5,10])
    ax.set_title('Vastus intermedius about the knee',fontsize=12,weight='bold')
    ax.legend(loc='upper center',bbox_to_anchor=(.49,-.31),frameon=False,ncol=3,fontsize=9)
    legend(fig,.049)
    # Route key belongs under anatomy only.
    fig.legends[-1].set_bbox_to_anchor((.26,.047))
    export(fig,'signs')
def gallery():
    pose();fig=plt.figure(figsize=(13,8.25));fig.text(.04,.948,'Eight right-side paths   /   OpenSim geometry',weight='bold',fontsize=18)
    fig.text(.04,.908,'Neutral pose  •  blue squares and orange circles mark attachment and guide points  •  individual views use different scales',fontsize=11)
    legend(fig,.865)
    labels=['Erector spinae','Semimembranosus','Vastus intermedius','Soleus','Medial gastrocnemius','Tibialis posterior','Gluteus maximus','Adductor magnus']
    for j,rec in enumerate(csv.DictReader((BASE/'summary.csv').open())):
        site=rec['site'];ks=pathkeys('ankle_frame_'+site if site=='med_gas_r' else site)
        bodies=[['pelvis','torso'],['pelvis','femur_r','tibia_r'],['femur_r','tibia_r'],['tibia_r','calcn_r','talus_r','toes_r'],['femur_r','tibia_r','talus_r','calcn_r','toes_r'],['tibia_r','talus_r','calcn_r','toes_r'],['pelvis','femur_r'],['pelvis','femur_r']][j]
        ref=bodies[0];ang=[90,8,0,0,0,-15,37,65][j]
        ax=fig.add_axes([.024+.243*(j%4),.461-.399*(j//4),.226,.326])
        pts=np.concatenate([points(q,ref) for q in ks]);lo,hi=pts[:,1].min(),pts[:,1].max()
        low=[-.06,-.92,-.60,-.53,-.96,-.53,-.50,-.50][j];high=[.27,.13,.055,.015,-.30,.015,.13,.13][j]
        xx=[(-.20,.20),(-.25,.21),(-.18,.18),(-.15,.20),(-.15,.20),(-.15,.19),(-.29,.25),(-.28,.27)][j]
        draw(ax,bodies,ref,ang,ks,(xx,(low,high)))
        fig.text(.136+.243*(j%4),.804-.399*(j//4),labels[j],ha='center',weight='bold',fontsize=13)
    fig.text(.5,.023,'Medial gastrocnemius uses the ankle-centered survey attachment. See the sign comparison for the heel alternative.',ha='center',fontsize=10)
    export(fig,'all_paths')
if __name__=='__main__':
    vals=audit();lumbar();compare(vals);gallery()
    log('Saved posed OpenSim overlays, signed joint comparisons, and coverage maps.')


