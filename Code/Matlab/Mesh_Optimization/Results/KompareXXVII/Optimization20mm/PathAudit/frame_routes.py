"""Plot frame changes from model data. All geometric calculations use metres."""
from show_paths import (HERE, BASE, pose, points, draw, blue, red, gray, teal,
                        m, s, sets, Line2D, plt, patheffects, save, station)
import csv
import json
import numpy as np
from scipy.io import loadmat
from matplotlib.patches import Circle, Ellipse
from matplotlib.ticker import MultipleLocator

ink='#173341'
def mat(path):
    return loadmat(path, simplify_cells=True)
CAM=BASE.parents[1]/'Vas_Pam_20mm_Result_cam_20261014_0416.mat'
V=mat(CAM)
C=V['ctxCamBest']
saved=V['predBest']
opt=saved['routeInfo']
start=V['routeInfoBase']
neutral=int(np.argmin(abs(C['phiD'])))
deep=int(np.argmin(C['phiD']))
assert C['phiD'][neutral]==0 and C['CrossPoint']==opt['CrossPoint']==6
tip=np.asarray(saved['pEnd'])
np.testing.assert_allclose(tip,V['xFixed'][3:6],atol=1.e-12)
newcam=json.loads((BASE/'Recheck/cam_summary.json').read_text())[2]
tip_trial=tip+np.r_[newcam['x'][2:4],0]
trial=mat(BASE/'Recheck/stations.mat')['robot'][:,:,-1]
newsemi=json.loads((BASE/'Recheck/semi_summary.json').read_text())[1]
sites=['ercspn_r','semimem_r','vas_int_r','soleus_r','med_gas_r','tib_post_r','glut_max_r','add_mag_r']
labels=['Erector spinae','Semimembranosus','Vastus intermedius','Soleus','Medial gastrocnemius','Tibialis posterior','Gluteus maximus','Adductor magnus']
frames={'pelvis':'P','femur_r':'F','tibia_r':'T','calcn_r':'C','torso':'U'}
def crossing(key):
    bodies=[p[0] for p in sets[key]]
    return [i for i in range(1,len(bodies)) if bodies[i]!=bodies[i-1]] if len(bodies)>2 else []
def camdata(d,j):
    xyz=d['raw'][:,:,j].copy()
    tf=C['T_f_t1'][:,:,j]
    xyz[5:]=xyz[5:]@tf[:3,:3].T+tf[:3,3]
    active=np.flatnonzero(d['active'][:,j])
    first=active[active>=5][0]
    np.testing.assert_allclose(xyz[5],xyz[first],atol=1e-10)
    np.testing.assert_allclose(d['raw'][8,:,j],tip,atol=1e-10)
    if d is opt:
        v=saved['Location'][:,:,j].copy()
        tf2=C['T_Pam'][:,:,j]
        v[5:]=v[5:]@tf2[:3,:3].T+tf2[:3,3]
        np.testing.assert_allclose(xyz,v,atol=1e-9)
    return xyz,active,first
def check():
    # Verify physical frame ownership by changing just one joint at a time.
    pose()
    hip=m.getCoordinateSet().get('hip_flexion_r')
    saved_hip=hip.getValue(s)
    assert abs(saved_hip)<1e-10
    rows=[];moves=[]
    for site in sites:
        if site=='vas_int_r':continue
        for prefix in ['start_','optimized_']:
            key=prefix+site
            for i,(body,p) in enumerate(sets[key]):
                rows.append(dict(site=site,version=prefix[:-1],point=i+1,frame=body,
                       star=int(i in crossing(key)),x_mm=p[0]*1000,y_mm=p[1]*1000,z_mm=p[2]*1000))
            if site not in ('semimem_r','glut_max_r'):continue
            source=mat(BASE/(site+'_routed_verified.mat'))['result']
            assert sorted(set(source['cross']))==[i+1 for i in crossing(key)]
            if prefix=='optimized_':
                np.testing.assert_allclose(source['points_m'],[p for b,p in sets[key]],atol=1e-10)
            lengths=[]
            for h,k in [(0,0),(30,0),(0,-45)]:
                hip.setValue(s,np.deg2rad(h),False)
                pose(k=k)
                pp=points(key,'pelvis')
                lengths.append(np.linalg.norm(np.diff(pp,axis=0),axis=1)*1000)
            hip.setValue(s,saved_hip,False);pose()
            a,b,c=lengths
            for d,joint in [(b-a,'femur_r'),(c-a,'tibia_r')]:
                ix=[i-1 for i in crossing(key) if sets[key][i][0]==joint]
                assert np.flatnonzero(abs(d)>1e-6).tolist()==ix,(key,joint,d)
            for i,v in enumerate(a):
                moves.append(dict(site=site,path=prefix[:-1],segment=f'{i+1}-{i+2}',neutral_mm=v,
                                    change_hip_plus30_mm=b[i]-v,change_knee_minus45_mm=c[i]-v))
    save('route_frame_points.csv',rows)
    save('segment_motion.csv',moves)
    camrows=[]
    for tag,d in [('start',start),('optimized',opt)]:
        for j,angle in enumerate(C['phiD']):
            xyz,active,first=camdata(d,j)
            for k,p in enumerate(d['raw'][:,:,j]):
                camrows.append(dict(route=tag,knee_deg=angle,point=k+1,body='t1' if k>=5 else 'femur',
                                active=int(k in active),crosspoint_row=int(k==5),first_active_tibia=int(first==k),
                                tibial_insertion=int(k==8),x_local_mm=p[0]*1000,y_local_mm=p[1]*1000,
                                x_femur_mm=xyz[k,0]*1000,y_femur_mm=xyz[k,1]*1000))
    save('cam_frame_points.csv',camrows)
    # Confirm the later trial moved the insertion relative to the frozen design.
    q0=next(row for row in csv.DictReader((BASE/'Recheck/cam_contacts.csv').open()) if float(row['knee_deg'])==0 and int(row['point'])==9)
    np.testing.assert_allclose((trial[:3,:3]@tip_trial+trial[:3,3])[:2]*1000,
                               [float(q0['anterior_mm']),float(q0['superior_mm'])],atol=1e-7)
    print('Stored frame indices, OpenSim motion at hip and knee, both 100-pose cam paths, and trial insertion verified.')
def key_handles():
    return [Line2D([],[],ls='--',color=blue,lw=2.2,marker='s',label='Starting path'),
            Line2D([],[],color=red,lw=2.2,marker='o',label='Optimized path'),
            Line2D([],[],ls='',color=ink,marker='*',ms=14,label='CrossPoint  ·  first point in the next frame')]
def plotline(ax,p,col,stars):
    startpath=col==blue
    ax.plot(*p[:,:2].T,ls='--' if startpath else '-',lw=2.15,color=col,zorder=3,
            path_effects=[patheffects.Stroke(linewidth=3.9,foreground='white'),patheffects.Normal()])
    for i,v in enumerate(p):
        star=i in stars
        ax.plot(*v[:2],ls='',marker='*' if star else ('s' if startpath else 'o'),color=col,
                ms=(13.6 if startpath else 12.1) if star else 5.7,
                markeredgecolor='white',markeredgewidth=.75,zorder=(7 if star else 4)+(.25 if not startpath else 0))
def call(ax,p,text,tx,ty,side='left',size=10):
    ax.annotate(text,p[:2],xytext=(tx,ty),ha=side,va='center',color=ink,fontsize=size,zorder=11,
             arrowprops=dict(arrowstyle='-',shrinkA=1,shrinkB=6,lw=.85,color='#476570'),
             bbox=dict(fc='white',ec='none',alpha=.94,pad=.55))
def anatomy(ax,i,annotate=True):
    bodies=[['pelvis','torso'],['pelvis','femur_r','tibia_r'],[],['tibia_r','calcn_r','talus_r','toes_r'],
            ['femur_r','tibia_r','talus_r','calcn_r','toes_r'],['tibia_r','talus_r','calcn_r','toes_r'],
            ['pelvis','femur_r'],['pelvis','femur_r']][i]
    ref=bodies[0];ang=[90,8,0,0,0,-15,37,65][i]
    low=[-.06,-.92,0,-.53,-.96,-.53,-.54,-.50][i]
    high=[.27,.13,0,.015,-.30,.015,.13,.13][i]
    xx=[(-.20,.20),(-.47,.42),(),(-.15,.20),(-.15,.20),(-.15,.19),(-.31,.23),(-.28,.27)][i]
    draw(ax,bodies,ref,ang,[],(xx,(low,high)))
    a=np.deg2rad(ang)
    rot=np.array([[np.cos(a),0,-np.sin(a)],[0,1,0],[np.sin(a),0,np.cos(a)]])
    for tag,col in [('start_',blue),('optimized_',red)]:
        key=tag+sites[i];p=points(key,ref)@rot
        plotline(ax,p,col,crossing(key))
    if annotate and i in (1,6):
        anchors=([(-.25,-.07),(-.25,-.327),(-.25,-.47),(.149,-.575),(.149,-.696),(.149,-.815)] if i==1 else
                 [(-.226,.071),(-.23,-.057),(.102,-.097),(.102,-.242),(.102,-.444)])
        for j,(x,y) in enumerate(anchors):
            call(ax,p[j],f'{frames[sets[key][j][0]]}{j+1}',x,y,'left' if x>0 else 'right')
def cam_background(ax,j):
    # Only the analytic hardware features supplied by the MATLAB cam context.
    g=C['geo'];ft=C['T_f_t1'][:,:,j]
    ax.add_patch(Ellipse(g['femurProfileCenter'],2*g['femurEllipsePhysicalA'],2*g['femurEllipsePhysicalB'],
                         angle=np.rad2deg(g['femurEllipseTheta']),fc='#dce5ea',ec='#b6c6ce',lw=.85,zorder=1))
    ax.add_patch(Circle(g['femurCylCenter'],g['femurCylRadius'],fc='#b8ccd6',ec=gray,lw=.8))
    for center in ['tibiaUpper','tibiaLower']:
        ax.add_patch(Circle(ft[:2,:2]@g[center+'Center']+ft[:2,3],g[center+'Radius'],fc='#9cbac8',ec=gray,lw=.7))
    ax.plot(*ft[:2,3],marker='+',color=gray,ms=8,mew=1.3,zorder=2)
def cam(ax,j,showstart=False):
    cam_background(ax,j)
    for d,col in ([(start,blue),(opt,red)] if showstart else [(opt,red)]):
        p,ix,k=camdata(d,j)
        plotline(ax,p[ix],col,[list(ix).index(k)])
    # Draw the common fixed insertion with a second outline for the two paths.
    if showstart:
        ax.plot(*p[-1,:2],marker='s',ms=8.6,mfc='none',mec=blue,mew=1.15,zorder=8)
    ax.set_aspect('equal')
    return p
def export_fig(fig,name,alt):
    fig.savefig(HERE/(name+'.png'),dpi=166)
    fig.savefig(HERE/(name+'.pdf'),dpi=175)
    (HERE/(name+'_alt.txt')).write_text(alt+'\n',encoding='utf8')
    plt.close(fig)
def gallery():
    pose()
    fig=plt.figure(figsize=(14.6,9.6))
    fig.text(.036,.946,'Eight right-side paths   /   frame changes at neutral',fontsize=19,weight='bold')
    fig.text(.036,.902,'OpenSim geometry for seven paths     •     MATLAB cam design for vastus intermedius     •     Each panel has its own scale',fontsize=11.5)
    fig.legend(handles=key_handles(),loc='center',bbox_to_anchor=(.5,.849),ncol=3,frameon=False,handlelength=2.9,columnspacing=2.6)
    for i,label in enumerate(labels):
        x=.02+.242*(i%4);y=.462-.391*(i//4)
        ax=fig.add_axes([x,y,.234,.305])
        fig.text(x+.117,y+.32,label,ha='center',fontsize=13,weight='bold')
        if i!=2:anatomy(ax,i)
        else:
            p=cam(ax,neutral,True);ax.set(xlim=(-.29,.39),ylim=(-.70,.192));ax.set_axis_off()
            call(ax,p[0],'F1  origin',-.096,.116,'right')
            call(ax,p[6],'T7',.249,-.366)
            call(ax,p[7],'T8',.249,-.517)
            call(ax,p[8],'T9  insertion',-.06,-.647,'right')
            ax.text(-.24,-.195,'Cam at 0°',fontsize=10,weight='bold',ha='left',color=teal)
    fig.text(.5,.038,'P = pelvis     •     F = femur     •     T = tibia     •     Numbers follow the cable from its origin. Stars are shown on paths with more than two points.',ha='center',fontsize=10.5)
    fig.text(.5,.013,'At 0°, cam row 6 coincides with active contact T7. The starting and optimized cam paths share T9. Medial gastrocnemius uses the heel frame.',ha='center',fontsize=10)
    export_fig(fig,'eight_paths_verified','The first point on each new body carries a star. Semimembranosus follows P1, F2 (star), F3, T4 (star), T5, T6. Gluteus maximus follows P1, P2, F3 (star), F4, F5. The vastus panel shows the saved MATLAB cam rather than the older two-guide route. T7 is the first active optimized tibial contact at zero degrees, and the fixed tibial insertion is T9.')
if __name__=='__main__':
    check()
    gallery()
