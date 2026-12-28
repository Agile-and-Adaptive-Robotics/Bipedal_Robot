"""OpenSim Thelen2003 against the project's compliant-tendon implementation.
Independent OpenSim paths and MuJoCo spatial tendons. No parameter fitting.
Run with myo. Keep this script outside the source tree and use a fresh output path.
"""
import os,sys,argparse,math,json,csv,hashlib
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser()
p.add_argument('--spinal',type=Path,default=Path('D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal'))
p.add_argument('--out',type=Path,required=True)
args=p.parse_args()
out=args.out.resolve()
out.mkdir(parents=True,exist_ok=False)
os.chdir(out)
os.environ['NUMBA_CACHE_DIR']=str(out.parent/'numba_cache')
sys.path.insert(0,str(args.spinal/'physics_fidelity'))
from validate_thelen_dynamic import muscle,DynamicThelenBank,osim
import mujoco
osim.Logger.setLevelString('warn')
N=1000
R=.05
B=math.sqrt(.302**2-R**2)
dt_ref=.001
cases=[]
def trial(hinge,a,ang):
 kind='hinge' if hinge else 'length'
 model=osim.Model();model.setGravity(osim.Vec3(0))
 body=osim.Body('moving',1.,osim.Vec3(0),osim.Inertia(1.))
 joint=(osim.PinJoint if hinge else osim.SliderJoint)('testJoint',model.getGround(),osim.Vec3(0 if hinge else .302,0,0),osim.Vec3(0),body,osim.Vec3(0),osim.Vec3(0))
 coord=joint.updCoordinate();coord.setName('q')
 peak=.60 if hinge else .33*.100
 coord.setPrescribedFunction(osim.Sine(peak,2*math.pi,math.pi/2))
 coord.setDefaultIsPrescribed(True)
 model.addBody(body);model.addJoint(joint)
 m=muscle(angle=ang);m.setDefaultActivation(a)
 m.addNewPathPoint('origin',model.getGround(),osim.Vec3(0,R if hinge else 0,0))
 m.addNewPathPoint('insertion',body,osim.Vec3(B if hinge else 0,0,0))
 model.addForce(m)
 c=osim.PrescribedController(); c.addActuator(m); c.prescribeControlForActuator('test',osim.Constant(a));model.addController(c)
 model.finalizeConnections();s=model.initSystem();model.equilibrateMuscles(s)
 model.realizeDynamics(s)
 fiber=float(m.getFiberLength(s))
 manager=osim.Manager(model);manager.setIntegratorAccuracy(1e-9);manager.initialize(s)
 axis='0 0 1' if hinge else '1 0 0'
 xml=f'''<mujoco><option gravity="0 0 0" jacobian="dense"/><worldbody><site name="origin" pos="0 {R if hinge else 0} 0"/><body pos="{0 if hinge else .302} 0 0"><joint type="{'hinge' if hinge else 'slide'}" axis="{axis}"/><geom type="sphere" size=".01" mass="1"/><site name="insertion" pos="{B if hinge else 0} 0 0"/></body></worldbody><tendon><spatial><site site="origin"/><site site="insertion"/></spatial></tendon></mujoco>'''
 mj=mujoco.MjModel.from_xml_string(xml);d=mujoco.MjData(mj)
 name=f'{kind}_act{a:g}_pen{ang:g}'
 (out/(name+'.xml')).write_text(xml)
 model.printToXML(str(out/(name+'.osim')))
 records=[]
 for i in range(1,N+1):
  t=i*dt_ref
  state=manager.integrate(t);model.realizeDynamics(state)
  q=peak*math.cos(2*math.pi*t)
  d.qpos[0]=q
  mujoco.mj_forward(mj,d)
  records.append((t,coord.getValue(state),q,m.getLength(state),d.ten_length[0],m.getActivation(state),m.getFiberLength(state),m.getTendonForce(state),m.computeMomentArm(state,coord) if hinge else 0.,-float(d.ten_J[0,0]) if hinge else 0.))
 z=np.array(records)
 assert np.isfinite(z).all() and np.max(abs(z[:,1]-z[:,2]))<1e-8 and np.max(abs(z[:,3]-z[:,4]))<1e-8 and np.max(abs(z[:,5]-a))<1e-7
 assert np.max(abs(z[:,8]-z[:,9]))<1e-8
 pars=np.array([[1000.,.1,.2,.1*np.sin(ang),.033,0.,.3,1.8,10.]])
 for step in (2,1):
  dt=step*.001
  bank=DynamicThelenBank(pars,dt)
  bank.state[0]=math.sqrt(fiber**2-pars[0,3]**2)
  ref=z[step-1::step];arr=[]
  for row in ref:
   bank.commit(np.array([row[4]]),np.array([a]))
   arr.append((bank.force[0],math.hypot(bank.state[0],pars[0,3]),bank.error[0],bank.bounds[0]))
  x=np.array(arr)
  assert np.isfinite(x).all() and np.ptp(x[:,0])>1e-6
  summary=dict(case=kind,activation=a,pennation_rad=ang,step_ms=step,initial_fiber_m=fiber,L_min_m=ref[:,3].min(),L_max_m=ref[:,3].max(),length_max_error_m=max(abs(ref[:,3]-ref[:,4])),arm_max_error_m=max(abs(ref[:,8]-ref[:,9])),bound_hits=int(x[:,3].sum()),max_residual_N=max(abs(x[:,2])))
  tau1=ref[:,7]*ref[:,8];tau2=x[:,0]*ref[:,9]
  for key,u,v in [('force_N',ref[:,7],x[:,0]),('fiber_m',ref[:,6],x[:,1])]+([('torque_Nm',tau1,tau2)] if hinge else []):
   rms=float(np.sqrt(np.mean((v-u)**2)))
   summary.update({key+'_min':u.min(),key+'_max':u.max(),key+'_rmse':rms,key+'_max_error':max(abs(v-u)),key+'_pct_range':100*rms/np.ptp(u),key+'_R2':1-sum((u-v)**2)/sum((u-u.mean())**2)})
  trace=np.column_stack((ref,x,tau1,tau2))
  np.savetxt(out/f'{name}_{step}ms.csv',trace,delimiter=',',header='time_s,opensim_q,command_q,opensim_path_m,mujoco_path_m,activation,opensim_fiber_m,opensim_force_N,opensim_arm_m,mujoco_arm_m,python_force_N,python_fiber_m,residual_N,bound_hit,opensim_torque_Nm,python_torque_Nm',comments='')
  cases.append(summary)
  print(name,step,summary['bound_hits'],summary['force_N_pct_range'],summary.get('torque_Nm_pct_range'),flush=True)
for hinge in (False,True):
 for a,ang in ((.05,0.),(.3,0.),(.3,.3)): trial(hinge,a,ang)
with (out/'summary.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(cases[-1]));w.writeheader();w.writerows(cases)
(out/'versions.json').write_text(json.dumps(dict(opensim=osim.GetVersion(),mujoco=mujoco.__version__,sources={f:hashlib.sha256((args.spinal/'physics_fidelity'/f).read_bytes()).hexdigest() for f in ('validate_thelen_dynamic.py','thelen_dynamic.py','series_elastic.py')}),indent=2))
if any(c['bound_hits'] for c in cases):raise RuntimeError('Review clipped samples')
