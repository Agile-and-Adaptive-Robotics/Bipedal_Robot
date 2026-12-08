"""Reconstruct one W2L right-knee force update from saved voltage and positions."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
os.environ["CONDA_PREFIX"]=str(Path(sys.executable).parent)
import mujoco
import numpy as np

def compute(repo):
    assert mujoco.__version__=="2.3.7"
    root=repo/"Code/MuJoCo_SNS/spinal/virtual_walker_20261031"
    sys.path.insert(0,str(root))
    from native_kernel import NativeController, polynomial
    runs=root/"runs/W2L_VirtualWalker_Newer"
    folder=runs/"canonical108_ground_baseline_v1"
    meta=json.loads((runs/"IMPORT_AUDIT.json").read_text())
    source=repo/"Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer_Standalone.asim"
    assert hashlib.sha256(source.read_bytes()).hexdigest()==meta["source_sha256"]==json.loads((folder/"RESULT.json").read_text())["source_sha256"]
    bank=meta["muscles"]; names=[b["name"] for b in bank]
    ctrl=NativeController(source,bank)
    m=mujoco.MjModel.from_xml_path(str(folder/"model.xml")); d=mujoco.MjData(m)
    j=names.index("knee_R_flx");b=bank[j];dt=m.opt.timestep
    tid=mujoco.mj_name2id(m,mujoco.mjtObj.mjOBJ_TENDON,"route_knee_R_flx")
    aid=mujoco.mj_name2id(m,mujoco.mjtObj.mjOBJ_ACTUATOR,"knee_R_flx")
    kid=mujoco.mj_name2id(m,mujoco.mjtObj.mjOBJ_JOINT,"knee_R")
    assert min(tid,aid,kid)>=0 and dt==.002
    adr=m.jnt_dofadr[kid]
    neuron,_,coeff=next(row for row in ctrl.outputs if row[1]==j)
    with np.load(folder/"trajectory.npz") as z:
        assert list(z["neuron_names"])==ctrl.names and list(z["muscle_names"])==names
        t=z["t"];fx=z["forces"][:,j]
        # First sample at/after 3.4 s with both tensions strictly inside saturation.
        eligible=np.flatnonzero((t>=3.4)&(fx>1)&(fx<999)&(np.roll(fx,1)>1)&(np.roll(fx,1)<999))
        k=int(eligible[0])
        def length(q):
            d.qpos[:]=q;mujoco.mj_forward(m,d);return float(d.ten_length[tid])
        prev=length(z["q"][k-2]);q=z["q"][k-1].copy();L=length(q)
        r=float(d.actuator_moment[aid,adr]);direction=np.zeros(m.nv);direction[adr]=1.
        qm,qp=q.copy(),q.copy()
        mujoco.mj_integratePos(m,qm,direction,-1e-6);mujoco.mj_integratePos(m,qp,direction,1e-6)
        slope=(length(qp)-length(qm))/2e-6
        assert abs(slope+r)<1e-7
        v=float(z["neuro"][k,neuron]);v_mus=float(polynomial(coeff,.001*v))
        A,B,C,D=b["stimulus"];l0=b["resting_length"];vel=(L-prev)/dt
        f_act=max(0,B/(1+np.exp(C*(A-v_mus)))+D)*max(0,1-((L-l0)/b["lwidth"])**2)
        ks,kp,visc=b["kse"],b["kpe"],b["B"]
        Tprev=float(fx[k-1]);T=Tprev+dt*ks/visc*(kp*(L-l0)+visc*vel-(1+kp/ks)*Tprev+f_act)
        np.testing.assert_allclose(T,fx[k],rtol=1e-10,atol=1e-8)
        # Use the source's actual sensor adapter: Tension and Ib have different units.
        inputs=[(ctrl.names[n],kind,g.tolist()) for n,ix,kind,g,_ in ctrl.inputs if ix==j]
        return dict(time_s=t[k],previous_force_N=Tprev,Vmn_mV=v,adapter_coeffs=coeff.tolist(),muscle_input_V=v_mus,length_m=L,previous_length_m=prev,velocity_m_s=vel,active_force_N=f_act,computed_N=T,archive_N=fx[k],moment_arm_m=r,torque_Nm=r*T,sensor_adapters=inputs,neuron=ctrl.names[neuron],tendon="route_knee_R_flx",actuator=b["name"])
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"));p.add_argument("--out",type=Path)
    a=p.parse_args();result=json.dumps(compute(a.repo),indent=2);print(result)
    if a.out:a.out.write_text(result,encoding="utf-8")

