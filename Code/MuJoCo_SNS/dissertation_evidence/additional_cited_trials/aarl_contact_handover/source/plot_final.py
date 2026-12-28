from pathlib import Path
import sys,json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent.parent;name=sys.argv[1];s=json.loads((R/'runs'/(name+'.json')).read_text());z=np.load(R/'runs'/(name+'.npz'));out=R/'media'/name;out.mkdir(exist_ok=True)
w=(z['time']>=20)&(z['time']<=24);t=z['time'][w];plt.rcParams.update({'font.family':'Arial','font.size':10});fig,axs=plt.subplots(8,1,figsize=(10,14),sharex=True);c=['#4477AA','#EE7733'];sty=['-','--']
for side in range(2):
 label=['R','L'][side];axs[0].plot(t,z['rg'][w,2*side+1]-z['rg'][w,2*side],c=c[side],ls=sty[side],label=label+' RG F minus E')
 for prefix,ls in [('PF_E1_','-'),('PF_F1_','--')]:
  n=prefix+label.lower();axs[1].plot(t,z['pf_voltage'][w,s['pf_names'].index(n)],c=c[side],ls=ls,label=n)
 n='bifemsh_'+label.lower();axs[2].plot(t,z['mn_voltage'][w,s['actuator_names'].index(n)],c=c[side],ls=sty[side],label=label+' knee-flexor MN')
 axs[3].plot(t,np.rad2deg(z['knee_coordinate'][w,side]),c=c[side],ls=sty[side],label=label+' knee')
 axs[4].plot(t,z['contact_loads'][w,side].sum(axis=1),c=c[side],label=label+' measured')
 axs[4].plot(t,z['stance_load_request'][w,side],c=c[side],ls='--',label=label+' planned')
 axs[5].plot(t,1000*z['mesh_clearance'][w,side],c=c[side],label=label+' mesh')
 if 'swing_clearance_target'in z:axs[5].plot(t,1000*z['swing_clearance_target'][w,side],c=c[side],ls=':',label=label+' target')
 axs[6].plot(t,z['contact_confidence'][w,side],c=c[side],ls=sty[side],label=label+' confidence')
 if 'swing_lift_force'in z:axs[7].plot(t,z['swing_lift_force'][w,side],c=c[side],ls=sty[side],label=label+' virtual lift task')
labels=['RG voltage difference\n(relative mV)','PF voltage\n(relative mV)','MN voltage\n(relative mV)','Knee angle (deg)\nflexion negative','Normal force (N)','Whole-foot height\n(mm)','Contact confidence','Lift task (N)\nthrough muscles']
for ax,label in zip(axs,labels):ax.set_ylabel(label);ax.legend(loc='upper right',fontsize=10,ncol=2);ax.grid(alpha=.2);ax.spines[['top','right']].set_visible(False)
axs[3].axhline(-1,color='.4',ls=':',lw=1);axs[5].axhline(0,color='.4',ls=':',lw=1);axs[-1].set_xlabel('Time (s)')
fig.suptitle('CAD robot: neural rhythm, contact handover, and ground stepping',fontsize=14,y=.995)
fig.text(.5,.008,'SNS sets rhythm; the allocator supplies posture and swing-clearance MN currents.\nDashed planned loads are controller requests, distinct from measured ground forces.',ha='center',fontsize=9)
fig.tight_layout(rect=[0,.04,1,.98])
for ext in ['png','pdf','svg']:fig.savefig(out/('NEURAL_AND_MECHANICS.'+ext),dpi=180)
plt.close(fig);print(out)
