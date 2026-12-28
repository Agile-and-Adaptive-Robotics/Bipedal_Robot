"""Two independent tests for the dissertation. Use a new --out directory per run."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

for variable in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[variable]='1'
os.environ['CONDA_PREFIX']=str(Path(sys.executable).parent)

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('mode',choices=['length','knee'])
parser.add_argument('--repo',type=Path,default=Path('D:/GitHub/Bipedal_Robot'))
parser.add_argument('--out',type=Path,required=True)
args=parser.parse_args()
spinal=args.repo/'Code/MuJoCo_SNS/spinal'
physics=spinal/'physics_fidelity'
files=args.repo/'Solid_Models/OpenSim/Gait2392_Robotbody/mjc/gait2392_simbody'
source=files/'gait2392_simbody.osim'
xml=files/'gait2392_simbody_cvt3.xml'
signfile=spinal/'hunt_training/runs/ik_audit/fk_signs.json'
sys.path[:0]=[str(physics),str(spinal),str(spinal/'functional_gait2392')]
folder=args.out.resolve()
folder.mkdir(parents=True,exist_ok=False)
os.environ['NUMBA_CACHE_DIR']=str(folder/'numba_cache')
os.environ['AARL_MODEL']=str(xml)
os.chdir(folder)
import numpy as np
import opensim as osim
from validate_thelen_dynamic import muscle
from thelen_dynamic import DynamicThelenBank,parameters_from_osim

def stats(ours,ref):
    ours=np.asarray(ours)
    ref=np.asarray(ref)
    if not np.all(np.isfinite([ours,ref])):
        raise ValueError('Non-finite measurement')
    delta=ours-ref
    rmse=float(np.sqrt(np.mean(delta**2)))
    span=float(np.ptp(ref))
    return {'rmse':rmse, 'max_abs':float(np.max(np.abs(delta))), 'reference_range':span,
            'rmse_pct_of_range':100*rmse/span if span>1e-12 else None}

def length_test():
    # Same law and initial pose construction as validate_thelen_dynamic.py.
    lopt=.100
    amp=.33*lopt
    mean=.302
    results=[]
    for a,angle in ((.05,0.),(.3,0.),(.3,.3)):
        model=osim.Model()
        model.setGravity(osim.Vec3(0))
        body=osim.Body('moving',1.,osim.Vec3(0),osim.Inertia(1.))
        joint=osim.SliderJoint('slide',model.getGround(),osim.Vec3(mean,0,0),
                  osim.Vec3(0),body,osim.Vec3(0),osim.Vec3(0))
        coordinate=joint.updCoordinate()
        coordinate.setName('x')
        coordinate.setPrescribedFunction(osim.Sine(amp,2*math.pi,math.pi/2))
        coordinate.setDefaultIsPrescribed(True)
        model.addBody(body)
        model.addJoint(joint)
        m=muscle(angle=angle)
        m.setDefaultActivation(a)
        m.addNewPathPoint('o',model.getGround(),osim.Vec3(0))
        m.addNewPathPoint('i',body,osim.Vec3(0))
        model.addForce(m)
        control=osim.PrescribedController()
        control.addActuator(m)
        control.prescribeControlForActuator('test',osim.Constant(a))
        model.addController(control)
        model.finalizeConnections()
        state=model.initSystem()
        model.equilibrateMuscles(state)
        model.realizeDynamics(state)
        height=lopt*math.sin(angle)
        pars=np.array([[1000.,lopt,.2,height,.033,0.,.3,1.8,10.]])
        manager=osim.Manager(model)
        manager.setIntegratorAccuracy(1e-9)
        manager.initialize(state)
        def read(s):
            model.realizeDynamics(s)
            return [s.getTime(),m.getLength(s),m.getActivation(s),m.getTendonForce(s),m.getFiberLength(s)]
        # Reference every millisecond, including the stationary initial instant.
        ref=np.array([read(state)]+[read(manager.integrate(step*.001)) for step in range(1,1001)])
        if not np.isfinite(ref).all():
            raise RuntimeError('Non-finite OpenSim reference')
        np.testing.assert_allclose(ref[:,0],np.arange(1001)*.001,atol=1e-8,rtol=0)
        np.testing.assert_allclose(ref[:,1],mean+amp*np.cos(2*np.pi*ref[:,0]),atol=1e-8,rtol=0)
        np.testing.assert_allclose(ref[:,2],a,atol=1e-7,rtol=0)
        for stride in (2,1):
            dt=.001*stride
            bank=DynamicThelenBank(pars,dt)
            bank.state[0]=math.sqrt(ref[0,4]**2-height**2)
            rows=[]
            for t,L,act,F,Lf in ref[stride::stride]:
                bank.commit(np.array([L]),np.array([act]))
                rows.append([t,L,act,F,bank.force[0],Lf,math.hypot(bank.state[0],height),bank.error[0],bank.bounds[0]])
            data=np.array(rows)
            tag=f'a{a:g}_pen{angle:g}_{stride}ms'
            np.savetxt(folder/(tag+'.csv'),data,delimiter=',',comments='',
                       header='time_s,Lmt_m,activation,OpenSim_N,Python_N,OpenSim_fiber_m,Python_fiber_m,residual_N,bound')
            if not np.isfinite(data).all() or np.any(data[:,8]):
                raise RuntimeError('Invalid or bound-limited trajectory '+tag)
            aligned=data[2//stride-1::2//stride]  # common 2 ms grid, no initial sample
            results.append(dict(case=tag, Lmt_amplitude_m=amp,
                         reference_fiber_range_over_optimal=[float(ref[:,4].min()/lopt),float(ref[:,4].max()/lopt)],
                         force_N=stats(aligned[:,4],aligned[:,3]),fiber_m=stats(aligned[:,6],aligned[:,5]),
                         max_abs_residual_N=float(np.max(abs(data[:,7])))))
    return results

def knee_test():
    import mujoco
    from mechanics import CoupledArms,JOINTS
    import bsolve_ik as B
    names=[f+'_'+s for s in ('r','l') for f in ('vas_med','vas_int','vas_lat','bifemsh')]
    params=parameters_from_osim(source,names,beta=0.)
    signs={r['coordinate']:r['sign'] for r in json.loads(signfile.read_text())}
    model=osim.Model(str(source))
    model.setUseVisualizer(False)
    state=model.initSystem()
    coords=model.getCoordinateSet()
    muscles=[model.getMuscles().get(n) for n in names]
    ref_pars=np.array([[u.getMaxIsometricForce(),u.getOptimalFiberLength(),u.getTendonSlackLength()] for u in muscles])
    np.testing.assert_allclose(params[:,:3],ref_pars,atol=1e-12,rtol=1e-9)
    mj,d=B.build_air_model(False)
    arms=CoupledArms(mj)
    aids=np.array([mj.actuator(n).id for n in names])
    if min(aids)<0:raise ValueError('Missing muscle')
    rows=[]
    for deg in range(-90,1,5):
        for name in JOINTS:
            val=math.radians(deg) if name.startswith('knee_angle_') else 0.
            coords.get(name).setValue(state,val,False)
            coords.get(name).setSpeedValue(state,0.)
            d.qpos[mj.joint(name).qposadr[0]]=val*signs[name]
        d.qvel[:]=0.
        arms.project(d)
        mujoco.mj_forward(mj,d)
        A=arms.update(d).copy()
        fd=arms.finite_difference(d)
        model.realizePosition(state)
        rs=[]
        rm=[]
        for i,n in enumerate(names):
            joint='knee_angle_'+n[-1]
            j=JOINTS.index(joint)
            rs.append(float(muscles[i].computeMomentArm(state,coords.get(joint))))
            rm.append(A[j,aids[i]]*signs[joint])
            if abs(fd[j,aids[i]]-A[j,aids[i]])>1e-6:
                raise ValueError('Length derivative disagrees for '+n)
        for act in (.05,.30,.80):
            for u in muscles:u.setActivation(state,act)
            model.equilibrateMuscles(state)
            model.realizeDynamics(state)
            alphas=np.array([u.getActivation(state) for u in muscles])
            np.testing.assert_allclose(alphas,act,rtol=0.,atol=1e-7)
            Ls=np.array([u.getLength(state) for u in muscles])
            Lm=d.actuator_length[aids].copy()
            Fs=np.array([u.getTendonForce(state) for u in muscles])
            def predict(lengths):
                bank=DynamicThelenBank(params)
                bank.initialize(lengths,alphas)
                if np.any(bank.bounds) or not np.isfinite(bank.force).all():
                    raise ValueError('Invalid static force solution')
                return bank.force.copy()
            Fsame=predict(Ls)
            Fm=predict(Lm)
            for i,n in enumerate(names):
                rows.append(dict(knee_deg=deg,activation=act,muscle=n,OpenSim_m=Ls[i],MuJoCo_m=Lm[i],
                          OpenSim_arm_m=rs[i],MuJoCo_arm_m=rm[i],OpenSim_N=Fs[i],same_length_N=Fsame[i],
                          converted_N=Fm[i],OpenSim_Nm=rs[i]*Fs[i],force_only_Nm=rs[i]*Fsame[i],
                          arm_only_Nm=rm[i]*Fs[i],converted_Nm=rm[i]*Fm[i]))
    with (folder/'knee.csv').open('w',newline='') as fp:
        out=csv.DictWriter(fp,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    if not np.isfinite([[val for key,val in row.items() if key!='muscle'] for row in rows]).all():
        raise RuntimeError('Non-finite knee data')
    report=[]
    for n in names:
        for a in (.05,.30,.80):
            sel=[row for row in rows if row['muscle']==n and row['activation']==a]
            def col(key):return np.array([row[key] for row in sel])
            report.append(dict(muscle=n,activation=a,n_poses=len(sel),
                 force_only_Nm=stats(col('force_only_Nm'),col('OpenSim_Nm')),
                 arm_only_Nm=stats(col('arm_only_Nm'),col('OpenSim_Nm')),
                 converted_Nm=stats(col('converted_Nm'),col('OpenSim_Nm')),
                 opposite_sign_count=int(np.sum(col('converted_Nm')*col('OpenSim_Nm')<0))))
    return report

start=time.perf_counter()
summary=length_test() if args.mode=='length' else knee_test()
paths=[Path(__file__).resolve(),physics/'thelen_dynamic.py',physics/'validate_thelen_dynamic.py',physics/'series_elastic.py']
if args.mode=='knee':
    paths.extend([source,xml,signfile,spinal/'functional_gait2392/mechanics.py',spinal/'bsolve_ik.py',spinal/'runner.py'])
report=dict(mode=args.mode,opensim=osim.GetVersion(),python=sys.version,
            sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
            calculation_s=time.perf_counter()-start,results=summary)
(folder/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf8')
print(folder/'summary.json')

