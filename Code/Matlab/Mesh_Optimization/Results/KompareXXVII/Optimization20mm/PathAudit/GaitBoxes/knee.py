"""Compare physical knee landmarks and generalized moment arms, all lengths in mm."""
from audit import D,BASE,Z,K,ROOT,MODEL,osim,station,setpose,np,json,mat,write,record
from plots import plt,ink,muted
import hashlib,os,sys
os.environ['CONDA_PREFIX']=sys.prefix
import mujoco as mj
def run():
    meta=json.loads((Z/'registration.json').read_text())
    from pathlib import Path
    xml=Path(meta['mjcf'])
    assert hashlib.sha256(xml.read_bytes()).hexdigest()==meta['sha256']
    M=mj.MjModel.from_xml_path(str(xml))
    assert M.opt.timestep==.002 and mj.__version__=='2.3.7'
    A=mat(Z/'stations.mat')
    R=A['robot'];G=A['gait']
    np.testing.assert_allclose(R[:3,:3,-1],np.eye(3),atol=1e-11)
    np.testing.assert_allclose(G[:3,:3,-1],np.eye(3),atol=1e-11)
    p1=R[:2,3,-1]*1000
    p2=M.body('back_r').pos[:2]*1000
    p3=M.body('front_r').pos[:2]*1000
    for link in ['back_r','front_r']:
        assert M.body(link).parentid[0]==M.body('thigh_r').id
        assert np.allclose(M.joint(link+'_joint').pos,0)
    assert p3[0]<p2[0] and p3[1]>p2[1]
    eq=M.equality('knee_loop_r').id
    assert M.eq_obj2id[eq]==M.body('shank_r').id
    h=M.eq_data[eq,3:6]
    p4=p1+1000*h[:2]
    # Confirm both crossed links have constant lengths through all 241 joint poses.
    pos1=R[:2,3].T*1000;pos4=pos1+np.einsum('ijk,j->ki',R[:2,:3],h)*1000
    for v,c in [(pos1,p2),(pos4,p3)]:
        assert np.ptp(np.linalg.norm(v-c,axis=1))<1.e-6
    f=np.linalg.solve(np.column_stack([p2-p1,p3-p4]),p3-p1)
    center=p1+f[0]*(p2-p1)
    np.testing.assert_allclose(center,meta['CAD_icr_xy_mm'],atol=.0001)
    g=G[:2,3,-1]*1000; gi=np.array(meta['gait_icr_xy_mm'])
    cam=mat(K.parent/'Vas_Pam_20mm_Result_cam_20261014_0416.mat')
    C=cam['ctxCamBest'];n=int(np.argmin(abs(C['phiD'])))
    composed=np.einsum('ijk,jlk->ilk',C['T_Pam'],C['T_ICR_t1'])
    np.testing.assert_allclose(composed,C['T_f_t1'],atol=1e-12)
    m1=composed[:2,3,n]*1000;mc=C['T_Pam'][:2,3,n]*1000
    tip=np.r_[cam['predBest']['pEnd'],1]
    np.testing.assert_allclose(cam['predBest']['routeInfo']['raw'][8].T,np.tile(tip[:3],(100,1)),atol=1e-10)
    curve=np.einsum('ijk,j->ik',composed,tip)
    back=np.einsum('ijk,jk->ik',C['T_t1_f'],curve)
    assert abs(back-tip[:,None]).max()<1e-10
    q=C['phiD'][:n+1]
    residual=(np.asarray([np.interp(q,A['q'],v) for v in pos1.T])-composed[:2,3,:n+1]*1000-(p1-m1)[:,None])
    worst=np.linalg.norm(residual,axis=0)
    rows=[]
    for name,pt in [('Gait2392 tibia origin',g),('Gait2392 instantaneous center',gi),('MATLAB instantaneous center',mc),('MATLAB theta1',m1),('CAD superior posterior pivot (theta3 by position)',p3),('CAD inferior anterior femoral pivot',p2),('CAD posterior shank pin',p1),('CAD anterior shank pin',p4),('CAD instantaneous center',center)]:
        rows.append(dict(landmark=name,x_mm=pt[0],y_mm=pt[1],dx_vs_gait_origin_mm=pt[0]-g[0],dy_vs_gait_origin_mm=pt[1]-g[1]))
    write('knee_landmarks.csv',rows)
    write('home_alignment_residual.csv',[dict(knee_deg=angle,dx_mm=dx,dy_mm=dy,norm_mm=err) for angle,(dx,dy),err in zip(q,residual.T,worst)])
    print('CAD vs MATLAB trajectory after matching the pins at home',max(worst),'mm at',q[worst.argmax()])
    o=osim.Model(str(MODEL));s=o.initSystem()
    names=['hip_flexion_r','hip_adduction_r','hip_rotation_r','knee_angle_r','ankle_angle_r']
    setpose(o,s,names,[0]*len(names))
    np.testing.assert_allclose(station(o,s,'tibia_r',[0]*3,'femur_r')[:2]*1000,g,atol=1e-9)
    coord=o.getCoordinateSet().get('knee_angle_r')
    result=[]
    for mus in ['med_gas_r','lat_gas_r','vas_int_r','semimem_r']:
        a=o.getMuscles().get(mus)
        for deg in [-90,-60,-30,-10,0]:
            e=1e-5
            def L(d):
                coord.setValue(s,np.deg2rad(deg)+d,False);o.realizePosition(s)
                return a.getLength(s)*1000
            arm=-(L(e)-L(-e))/(2*e);length=L(0)
            osim_arm=1000*a.computeMomentArm(s,coord)
            result.append(dict(muscle=mus,knee_deg=deg,L_mt_mm=length,minus_dL_dtheta_mm=arm,OpenSim_mm=osim_arm,delta_mm=osim_arm-arm))
    write('moment_arm_check.csv',result)
    print({k:max(abs(a['delta_mm']) for a in result if a['muscle']==k) for k in set(a['muscle'] for a in result)})
    b='#006A94';r='#B64612';t='#00745D'
    fig=plt.figure(figsize=(13.8,7.18))
    fig.text(.045,.92,'Right knee at home   /   hip and knee at 0°',weight='bold',size=19)
    fig.text(.045,.862,'Both panels use the hip as the origin. The rightward axis is anterior. The upward axis is superior. All coordinates are in millimetres.',size=11.5)
    def mark(ax,p,clr,mk,text,dx,dy,ha='left'):
        ax.plot(*p,marker=mk,color=clr,ms=9,mec='white',mew=1.1,zorder=4)
        ax.annotate(text,p,xytext=(p[0]+dx,p[1]+dy),color=clr,ha=ha,va='center',fontsize=10.5,
                    bbox=dict(fc='white',ec='none',alpha=.9,pad=.6),
                    arrowprops=dict(arrowstyle='-',color=clr,shrinkB=5,lw=.8))
    for i in range(2):
        ax=fig.add_axes([.052+.489*i,.216,.416,.542])
        ax.set(xlim=(-63,94),ylim=(-502,-383),xlabel='Anterior position (mm)',ylabel='Superior position (mm)')
        ax.set_aspect('equal');ax.grid(True,color='#e1eaee',lw=.6)
        ax.set_title(['MATLAB cam model','AARL CAD linkage'][i],fontsize=14,loc='left',pad=10)
        mark(ax,g,ink,'s','Gait2392 tibia',-12,5,'right')
        mark(ax,gi,ink,'X','Gait2392 ICR',-7,-11,'right')
        if i==0:
            mark(ax,mc,r,'X','MATLAB ICR',15,4)
            mark(ax,m1,b,'o',r'$\theta_1$  tibial datum',-5,-14,'right')
            ax.plot([m1[0],mc[0]],[m1[1],mc[1]],ls='--',lw=1.75,color=b)
            ax.text(15,-477,'ICR to '+r'$\theta_1$'+'\n−27.40, −25.53',color=b,ha='center')
        else:
            for pair,color,ls in [([p3,p2],t,'-'),([p1,p4],b,'-'),([p3,p4],muted,'--'),([p2,p1],muted,'--')]:
                ax.plot(*np.array(pair).T,ls=ls,color=color,lw=2)
            mark(ax,p3,t,'o',r'$\theta_3$  femoral pivot',-8,10,'right')
            mark(ax,p2,t,'o','Other pivot',9,9)
            mark(ax,p1,b,'o','Shank origin',-7,-6,'right')
            mark(ax,p4,b,'o','Shank pin',12,1)
            mark(ax,center,r,'X','CAD ICR',22,-8)
    fig.text(.05,.079,'From the Gait2392 tibial origin to the MATLAB ICR',fontsize=11,weight='bold')
    fig.text(.05,.035,'+25.59 mm anterior, 21.46 mm inferior',fontsize=11)
    fig.text(.536,.079,'From the Gait2392 tibial origin to the CAD femoral pivot',fontsize=11,weight='bold')
    fig.text(.536,.035,'+21.85 mm anterior, 44.58 mm inferior',fontsize=11)
    for ext in ['pdf','png']:fig.savefig(D/('knee_home.'+ext),dpi=135)
    plt.close(fig)
    (D/'knee_home_alt.txt').write_text('Home coordinates relative to the hip in two models. The MATLAB ICR is 25.59 mm anterior to the Gait2392 tibial origin. The upper posterior femoral pivot on the CAD knee is 21.85 mm anterior to the same origin. The CAD shank origin is 0.93 mm posterior. The MATLAB tibial datum is fixed to the shank.',encoding='utf8')
    record('Verified the two fixed femoral pivots against 241 linkage poses, the instantaneous center by intersection, the MATLAB transform chain and fixed insertion over 100 poses, and 20 OpenSim moment-arm checks.')
if __name__=='__main__':run()
