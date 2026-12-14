"""Which muscles put torque on the lumbar joint, from a recorded trial.

    D:\\Anaconda\\envs\\myo\\python.exe lumbar_torque.py <trial name> [trial name ...]

At times 1.0 to 8.0 s in steps of 0.5 s: the recorded pose sets every muscle's moment arm about the lumbar extension
joint; the recorded activation times the actuator's gain gives its force; the product is its torque on that joint.
Positive = extends the trunk, negative = bends it forward. Prints the net torque and the largest terms.
"""
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
XML = r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml"
m = mujoco.MjModel.from_xml_path(XML)
d = mujoco.MjData(m)
dof = int(m.joint("lumbar_extension").dofadr[0])
names = [mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_ACTUATOR, i) for i in range(m.nu)]
gain = np.array([m.actuator_gainprm[i][0] for i in range(m.nu)])
print(f"{m.nu} actuators; gain range {gain.min():.1f} to {gain.max():.1f}; bias type {set(int(m.actuator_biastype[i]) for i in range(m.nu))}")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
for name in sys.argv[1:]:
    a = np.load(str(HERE / name / "config.npz"), allow_pickle=False)
    b = np.load(str(HERE / name / "config.aligned.npz"), allow_pickle=False)
    t, ctrl, tb, qp = a["t"], a["ctrl"], b["t"], b["qpos"]
    print(f"\n{name}")
    for tt in (1.0, 1.4, 1.8, 2.2, 2.6, 3.0, 3.6, 4.4, 5.4, 6.4, 7.4):
        k, kb = int(np.argmax(t >= tt)), int(np.argmax(tb >= tt))
        d.qpos[:] = qp[kb]
        mujoco.mj_forward(m, d)
        arm = np.array([d.actuator_moment[i, dof] for i in range(m.nu)])
        act = np.mean(ctrl[max(0, k - 100):k + 100], axis=0)
        tau = act * gain * arm
        order = np.argsort(tau)
        print(f"t {tt:4.1f} lumbar {np.degrees(qp[kb, m.joint('lumbar_extension').qposadr[0]]):7.1f} | net {tau.sum():8.1f} N m | "
              f"forward: " + ", ".join(f"{names[i]} {tau[i]:.1f}" for i in order[:4] if tau[i] < -.5) + f" | back: " + ", ".join(f"{names[i]} {tau[i]:.1f}" for i in order[::-1][:4] if tau[i] > .5)
              + f" | biggest arms " + ", ".join(f"{names[i]} {arm[i]:.3f}" for i in np.argsort(-np.abs(arm))[:8]))
