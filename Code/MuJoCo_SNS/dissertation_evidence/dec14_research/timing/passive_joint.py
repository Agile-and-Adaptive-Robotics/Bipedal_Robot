"""Timing of two passive joint laws in the same MuJoCo/Python loop.

From this folder run D:/Anaconda/envs/myo/python.exe passive_joint.py run1
and repeat with run2. Each folder is created once. The pulse stays inside
the joint limits, isolating the change in torque law from stop contact.
"""
import os,sys,platform,json,time,csv,hashlib
from pathlib import Path
os.environ.setdefault('CONDA_PREFIX',str(Path(sys.executable).parent))
import mujoco as mj
import numpy as np
DT=.002
J=.06
q0=.45
BATCH=30
PAIRS=20
PROFILE=[(.35,.4),(.15,-.1),(.50,0.)]
XML="""<mujoco model="passive hinge">
  <compiler angle="radian"/>
  <option gravity="0 0 0" integrator="implicitfast" timestep="0.002"/>
  <worldbody><body>
    <inertial pos="0 0 0" mass="1" diaginertia=".06 .06 .06"/>
    <joint name="hinge" type="hinge" axis="0 0 1" range="-.6 .6" limited="true"
           stiffness="0" damping="0" solreflimit=".02 1" solimplimit=".95 .95 .04 .5 2"/>
  </body></worldbody>
</mujoco>"""
def linear(q,v):
    return -2.*q-.15*v

def nonlinear(q,v):
    return -2.*q*(1.+q*q/.36)-.15*v*(1.+abs(v)/2.)

def run(m,d,law,n,trace=None):
    q,v,tau=d.qpos,d.qvel,d.qfrc_applied
    for _ in range(n):
        mj.mj_resetData(m,d)
        q[0]=q0
        for duration,drive in PROFILE:
            for j in range(round(duration/DT)):
                x,u=float(q[0]),float(v[0])
                passive=law(x,u)
                tau[0]=drive+passive
                mj.mj_step(m,d)
                if trace is not None:
                    assert d.ncon==0 and d.nefc==0 and abs(q[0])<.60
                    assert abs(v[0]-(u+DT*(drive+passive)/J))<1e-12
                    assert abs(q[0]-(x+DT*v[0]))<1e-12
                    assert (passive-law(x,0.))*u<=0.
                    trace.append([d.time,x,u,drive,passive,q[0],v[0]])
    return (float(q[0]),float(v[0]),float(d.time))

def main(out):
    assert mj.__version__=='2.3.7' and len(sys.argv)==2
    out.mkdir(exist_ok=False)
    m=mj.MjModel.from_xml_string(XML)
    d=mj.MjData(m)
    assert m.opt.timestep==DT
    stats={}
    ends={}
    for law in [linear,nonlinear]:
        trace=[]
        name=law.__name__
        ends[name]=run(m,d,law,1,trace)
        a=np.array(trace)
        assert a.shape==(500,7) and np.isfinite(a).all()
        np.savetxt(out/(name+'.csv'),a,delimiter=',',comments='',header='end_time_s,start_rad,start_rad_s,drive_Nm,passive_Nm,end_rad,end_rad_s')
        stats[name]=dict(samples=len(a),max_abs_angle_rad=float(abs(a[:,5]).max()),max_abs_speed_rad_s=float(abs(a[:,6]).max()),trace_sha256=hashlib.sha256(a.tobytes()).hexdigest(),final_rad=ends[name][0])
        assert run(m,d,law,5)==ends[name]
    times={k:[] for k in stats}
    with (out/'elapsed.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['pair','order','law','repeats','batch_ns','ms_per_second'])
        for i in range(PAIRS):
            for j,law in enumerate([linear,nonlinear] if i%2==0 else [nonlinear,linear]):
                start=time.perf_counter_ns()
                end=run(m,d,law,BATCH)
                elapsed=time.perf_counter_ns()-start
                assert end==ends[law.__name__]
                ms=elapsed/(BATCH*1e6)
                w.writerow([i+1,j+1,law.__name__,BATCH,elapsed,ms])
                f.flush()
                times[law.__name__].append(ms)
    timing={name:np.percentile(y,[25,50,75]).tolist() for name,y in times.items()}
    delta=np.array(times['nonlinear'])-np.array(times['linear'])
    result=dict(mujoco=mj.__version__,host=platform.node(),python=platform.python_version(),initial_angle=q0,initial_velocity=0,dt=DT,xml=XML,profile_s_Nm=PROFILE,trace=stats,timing_q25_median_q75_ms=timing,paired_median_diff_ms=float(np.median(delta)),nonlinear_slower_pairs=int((delta>0).sum()),pairs=PAIRS,repeats=BATCH)
    (out/'result.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(stats,timing,result['paired_median_diff_ms'],result['nonlinear_slower_pairs'])
if __name__=='__main__':
    main(Path(__file__).resolve().parent/sys.argv[1])
