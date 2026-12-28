from pathlib import Path
import sys
import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial.transform import Rotation
S=Path(r'D:\Users\Ben Bolen\CAD3DOF_20261102\contact_handover_20261103');stem=sys.argv[1];s=json.loads((S/'runs'/(stem+'.json')).read_text());z=np.load(S/'runs'/(stem+'.npz'));out=S/'media'/stem;out.mkdir(exist_ok=True);w=(z['time']>=20.)&(z['time']<=24.);t=z['time'][w];colors=['#4477AA','#EE7733'];plt.rcParams.update({'font.family':'Arial','font.size':10});fig,axs=plt.subplots(7,1,figsize=(9,12),sharex=True)
for k,label in [(0,'RG extensor, right'),(1,'RG flexor, right')]:axs[0].plot(t,z['rg'][w,k],color=colors[k],label=label)
pnames=s['pf_names']
for k,name in enumerate(['PF_E1_r','PF_F1_r']):axs[1].plot(t,z['pf_voltage'][w,pnames.index(name)],color=colors[k],label=name)
for k,name in enumerate(['bifemsh_r','bifemsh_l']):axs[2].plot(t,z['mn_voltage'][w,s['actuator_names'].index(name)],color=colors[k],label=name+' MN')
import mujoco
m=mujoco.MjModel.from_xml_path(s['model_path'])
for k,side in enumerate(['r','l']):
    j=mujoco.mj_name2id(m,mujoco.mjtObj.mjOBJ_JOINT,'thigh_'+side+'_joint');a=m.jnt_qposadr[j];q=z['qpos'][w,a:a+4];hip=Rotation.from_quat(q[:,[1,2,3,0]]).as_rotvec()[:,2];axs[3].plot(t,np.rad2deg(hip),color=colors[k],label=side.upper()+' hip')
    axs[4].plot(t,np.rad2deg(z['knee_coordinate'][w,k]),color=colors[k],label=side.upper()+' knee')
    load=z['contact_loads'][w,k].sum(axis=1);axs[5].plot(t,load,color=colors[k],label=side.upper()+' foot');axs[5].fill_between(t,0,load,color=colors[k],alpha=.12)
    axs[6].plot(t,1000*z['mesh_clearance'][w,k],color=colors[k],label=side.upper()+' whole mesh')
labels=['RG voltage\n(relative mV)','PF voltage\n(relative mV)','MN voltage\n(relative mV)','Hip angle (deg)','Knee angle (deg)\nflexion negative','Ground load (N)','Minimum foot\nheight (mm)']
for ax,label in zip(axs,labels):ax.set_ylabel(label);ax.grid(alpha=.2);ax.legend(loc='upper right',fontsize=9,ncol=2);ax.spines[['top','right']].set_visible(False)
axs[6].axhline(0,color='.4',lw=1,ls='--');axs[-1].set_xlabel('Time (s)');fig.suptitle('CAD robot: two cycles of harness-supported ground stepping',fontsize=14,y=.985);fig.text(.5,.018,'Actual vertical support is measured in the accompanying record. RG sets phase; the descending allocator supplies MN target currents.\nSoft ground contacts are retained; negative mesh height indicates modeled contact penetration.',ha='center',fontsize=9);fig.tight_layout(rect=[0,.055,1,.965]);fig.savefig(out/'NEURAL_AND_MECHANICS.png',dpi=180);fig.savefig(out/'NEURAL_AND_MECHANICS.pdf');fig.savefig(out/'NEURAL_AND_MECHANICS.svg');print('Saved neural/mechanics plots')