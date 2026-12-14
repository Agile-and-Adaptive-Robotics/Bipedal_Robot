"""Compare frame assignments and the measured effect of restoring the tibial insertion."""
from frame_routes import (HERE, pose, points, newsemi, opt, tip, tip_trial, np,
                          plt, blue, red, gray, ink, teal, call, export_fig)

def read(name):
    return np.genfromtxt(HERE/(name+'.csv'), delimiter=',', names=True)

def build():
    before=read('cam_fixed_insertion')
    after=read('cam_fixed_cable')
    for name in ('knee_deg','target_Nm','fixed_arm_m','fixed_length_m'):
        np.testing.assert_array_equal(before[name],after[name])
    q=after['knee_deg']
    assert (q==np.arange(-120,1)).all()
    assert (before['active']==(q<-12)).all() and after['active'].all()
    assert before['met'].sum()==38 and after['met'].sum()==121
    for tab in before,after:
        np.testing.assert_allclose(tab['margin_Nm'],tab['fixed_Nm']-tab['target_Nm'],atol=1e-8)
    np.testing.assert_allclose(after['L_m_m'],after['L0_m']*(1-after['strain']))
    t8=opt['seed20'][7]*1000
    fixed=tip*1000
    trial=tip_trial*1000
    delta=np.linalg.norm(fixed-t8)-np.linalg.norm(trial-t8)
    np.testing.assert_allclose(1000*(after['L_mt_m']-after['moved_length_m']),delta)
    rest=after['L0_m'][0]*1000
    new=after['tendon_m'][0]*1000
    prev=new-delta
    pose()
    old=points('optimized_semimem_r','femur_r')[:3,:]*1000
    robot=np.array([newsemi[k] for k in ('pelvis','first','second')])*1000
    fig=plt.figure(figsize=(15.1,6.35))
    fig.text(.03,.931,'Where the path changes frame and how the tendon length affects torque',fontsize=19,weight='bold')
    fig.text(.03,.866,'The hip guides belong to two different designs. The knee torque comparison holds the original tibial insertion fixed in both tests.',fontsize=12)
    a=fig.add_axes([.068,.263,.202,.47])
    b=fig.add_axes([.347,.263,.202,.47])
    c=fig.add_axes([.625,.263,.35,.47])
    for ax,title in zip((a,b,c),['First femoral guide','Cam to tibial insertion','Vastus intermedius at 620 kPa']):
        ax.set_title(title,weight='bold',loc='left',pad=12,fontsize=14)
        ax.grid(True,color='#dde6e9',linewidth=.65)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=10)
    for ax in (a,b):
        ax.set(xlabel='Anterior position (mm)',ylabel='Superior position (mm)')
    a.set(xlim=(-140,40),ylim=(-275,23),xticks=[-120,-80,-40,0,40])
    a.plot(0,0,'+',ms=11,mew=1.75,color=ink)
    a.text(8,-4,'Hip',fontsize=10)
    for pts,col,ls,mk in [(old,blue,'--','s'),(robot,red,'-','o')]:
        a.plot(*pts[:,:2].T,color=col,ls=ls,marker=mk,lw=2.1,ms=6)
        a.plot(*pts[1,:2],color=col,marker='*',mec='white',mew=.9,ms=16,zorder=6)
    call(a,old[1],'F2   −237 mm',-129,-217)
    call(a,robot[1],'F2   −60 mm',-32,-81)
    a.text(-133,-15,'AARL',color=red,weight='bold')
    a.text(-16,-151,'Survey',color=blue,weight='bold',fontsize=10)
    b.set(xlim=(-38,171),ylim=(-235,17),xticks=[0,40,80,120,160])
    for endpoint,col,ls,mk in [(trial,blue,'--','s'),(fixed,red,'-','o')]:
        b.plot([t8[0],endpoint[0]],[t8[1],endpoint[1]],ls=ls,color=col,lw=2.3)
        b.plot(*endpoint[:2],marker=mk,color=col,ms=7,mec='white',mew=.7)
    b.plot(*t8[:2],marker='o',color=ink,ms=6)
    call(b,t8,'T8  last guide',7,-23)
    call(b,trial,'Moved T9',-32,-149)
    call(b,fixed,'Saved T9',75,-190)
    b.text(-31,-67,'Tibia frame t1',color=gray,fontsize=10)
    ok=before['active'].astype(bool)
    c.axvspan(-12,0,color='#e8edf0',zorder=-1)
    for yy,mask,col,ls,mk,lab in [(after['target_Nm'],q<=0,gray,':','^','Torque target'),
                                (before['fixed_Nm'],ok,blue,'--','s',f'{prev:.3f} mm tendon'),
                                (after['fixed_Nm'],q<=0,red,'-','o',f'{new:.3f} mm tendon')]:
        c.plot(q[mask],yy[mask],color=col,ls=ls,marker=mk,lw=2.3,markevery=12,ms=5,label=lab)
    c.plot(q[~ok],np.zeros((~ok).sum()),'x',color=blue,ms=4)
    c.set(xlim=(-122,2),ylim=(-4,85),xlabel='Knee angle (°)',ylabel='Knee extension torque (N·m)')
    c.set_xticks(np.arange(-120,1,20))
    c.legend(loc='lower left',bbox_to_anchor=(0,-.424),ncol=2,fontsize=10.5,frameon=False,handlelength=2.6,columnspacing=1.3)
    fig.text(.068,.099,'The survey used semimembranosus alone.\nAARL groups it with semitendinosus.\nStars mark F2 at neutral.',va='center',fontsize=10.5,linespacing=1.45)
    fig.text(.347,.099,'Restoring T9 reduces '+r'$L_{mt}$'+f' by {abs(delta):.2f} mm.\nThe T8–T9 segment stays on the tibia,\nso the knee moment arm stays the same.',va='center',fontsize=10.5,linespacing=1.45)
    c.text(-118,6,'×   Infeasible with the longer tendon',fontsize=10,color=blue)
    export_fig(fig,'frame_and_tendon',
               f'Starred first femoral guide at 237 mm below hip in the OpenSim survey and 60 mm below hip for the AARL group. The saved tibial insertion shortens the final span by {abs(delta):.2f} mm. Seven 20 mm BPAs with resting length {rest:.2f} mm meet 38 of 121 targets with the original trial tendon and 121 of 121 with the shorter tendon. Crosses show infeasible angles from minus 12 to zero degrees.')
    print(f'All 121 paired rows checked. Terminal span change {delta:.6f} mm, minimum margin {min(after["margin_Nm"]):.6f} Nm.')
if __name__=='__main__':
    build()
