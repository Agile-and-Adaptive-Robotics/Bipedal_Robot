"""Where the torso is, and what the trunk muscles do, at recorded poses.

    D:\\Anaconda\\envs\\myo\\python.exe trunk_pose.py <trial name> [trial name ...]

For each trial and time: torso up-vector tilt (deg, positive = top of the trunk tipped forward), the torso center of
mass ahead of the lumbar joint (m), trunk-muscle lengths (m), their moment arms about the lumbar extension joint
(m, positive = drives the joint coordinate up), the gain that stands for each muscle's maximum force, and the
coordinate's range.
"""
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
XML = r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml"
m = mujoco.MjModel.from_xml_path(XML)
d = mujoco.MjData(m)
j = m.joint("lumbar_extension")
dof, adr = int(j.dofadr[0]), int(j.qposadr[0])
names = [mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_ACTUATOR, i) for i in range(m.nu)]
ai = {n: names.index(n) for n in ("ercspn_r", "ercspn_l", "intobl_r", "intobl_l", "extobl_r", "extobl_l", "psoas_r")}
torso = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_BODY, "torso")
print(f"lumbar_extension range {np.degrees(m.jnt_range[j.id])}, stiffness {m.jnt_stiffness[j.id]:.1f}, damping {m.dof_damping[dof]:.3f}; "
      f"torso mass {m.body_mass[torso]:.1f} kg, torso com {np.round(m.body_ipos[torso], 3)}")
for n in ai:
    k = ai[n]
    print(f"  {n:9s} gainprm {np.round(m.actuator_gainprm[k][:3], 2)} forcerange {m.actuator_forcerange[k]} gaintype {m.actuator_gaintype[k]}")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
for name in sys.argv[1:]:
    a = np.load(str(HERE / name / "config.npz"), allow_pickle=False)
    b = np.load(str(HERE / name / "config.aligned.npz"), allow_pickle=False)
    t, ctrl, tb, qp = a["t"], a["ctrl"], b["t"], b["qpos"]
    print(f"\n{name}")
    for tt in (1.0, 1.5, 1.8, 2.0, 2.2, 2.4, 2.6, 3.0, 4.0, 6.0):
        k, kb = int(np.argmax(t >= tt)), int(np.argmax(tb >= tt))
        d.qpos[:] = qp[kb]
        mujoco.mj_forward(m, d)
        up = d.xmat[torso].reshape(3, 3)[:, 1]
        fwd = d.xmat[torso].reshape(3, 3)[:, 0]
        origin = d.xpos[torso]
        com = d.xipos[torso]
        act = np.mean(ctrl[max(0, k - 25):k + 25], axis=0)
        print(f"t {tt:4.1f} joint {np.degrees(d.qpos[adr]):7.1f} | up tipped forward {np.degrees(np.arctan2(up[0], up[2])):7.1f} | com ahead of joint {com[0] - origin[0]:6.3f} m, above {com[2] - origin[2]:6.3f} m | "
              + " ".join(f"{n[:7]} len {d.actuator_length[ai[n]]:.3f} arm {d.actuator_moment[ai[n], dof]:+.3f} act {act[ai[n]]:.2f}" for n in ("ercspn_r", "extobl_r", "intobl_r", "psoas_r")))
