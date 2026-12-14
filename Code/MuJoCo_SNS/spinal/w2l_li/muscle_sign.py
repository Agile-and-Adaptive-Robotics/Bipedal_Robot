r"""Is a positive command on a tendon motor a pull in this engine build and in this model? Read only.
    D:\Anaconda\envs\myo\python.exe -I muscle_sign.py <static run folder>
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import io  # noqa: E402
import mujoco  # noqa: E402

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
OBJ = mujoco.mjtObj
print("mujoco", mujoco.__version__)

# 1. Toy model: a rod on a hinge, one tendon from the rod's tip to a fixed point ahead of it, one motor on the tendon.
TOY = """
<mujoco>
  <option gravity="0 0 0" integrator="implicitfast"/>
  <worldbody>
    <body name="rod" pos="0 0 1">
      <joint name="hinge" type="hinge" axis="0 1 0" pos="0 0 0"/>
      <geom type="capsule" fromto="0 0 0 0 0 -0.5" size="0.02" mass="1"/>
      <site name="tip" pos="0 0 -0.5"/>
    </body>
    <site name="anchor" pos="0.3 0 1"/>
  </worldbody>
  <tendon>
    <spatial name="t" width="0.005"><site site="anchor"/><site site="tip"/></spatial>
  </tendon>
  <actuator><motor name="mot" tendon="t" gear="1"/></actuator>
</mujoco>
"""
mt = mujoco.MjModel.from_xml_string(TOY)
dt = mujoco.MjData(mt)
jt = mujoco.mj_name2id(mt, OBJ.mjOBJ_JOINT, "hinge")
at = mujoco.mj_name2id(mt, OBJ.mjOBJ_ACTUATOR, "mot")
mujoco.mj_forward(mt, dt)
l0 = float(dt.ten_length[0])
dt.qpos[mt.jnt_qposadr[jt]] = 0.05
mujoco.mj_fwdPosition(mt, dt)                 # updates tendon lengths too (kinematics alone does not)
dl = (float(dt.ten_length[0]) - l0) / 0.05
dt.qpos[mt.jnt_qposadr[jt]] = 0.0
dt.ctrl[at] = 5.0
mujoco.mj_forward(mt, dt)
print("TOY: joint torque per newton of command %+.4f; tendon length change per radian of joint angle %+.4f" % (dt.qfrc_actuator[0] / 5.0, dl))
q0, l0 = float(dt.qpos[0]), float(dt.ten_length[0])
for _ in range(50):
    mujoco.mj_step(mt, dt)
print("TOY: 5 N of positive command for 50 steps of %g ms: joint angle %+.4f -> %+.4f rad; tendon %.4f -> %.4f m (%s)" % (
    1000 * mt.opt.timestep, q0, float(dt.qpos[0]), l0, float(dt.ten_length[0]), "shortens: a pull" if dt.ten_length[0] < l0 else "lengthens: a push"))

# 2. The same question for the left leg muscles of the robot model, at the reference posture.
m = mujoco.MjModel.from_xml_path(os.path.join(HERE, "w2l_li.xml"))
RES = json.load(open(os.path.join(sys.argv[1], "results.json"), encoding="utf-8"))
J = lambda n: mujoco.mj_name2id(m, OBJ.mjOBJ_JOINT, n)      # noqa: E731
A = lambda n: mujoco.mj_name2id(m, OBJ.mjOBJ_ACTUATOR, n)   # noqa: E731
d = mujoco.MjData(m)


def pose():
    d.qpos[:] = 0.0
    d.qpos[2] = 2.0
    d.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]
    for jn, deg in RES["reference_q_deg"].items():
        d.qpos[m.jnt_qposadr[J(jn)]] = math.radians(deg)
    d.qvel[:] = 0.0
    d.ctrl[:] = 0.0
    mujoco.mj_kinematics(m, d)


print("\nROBOT: joint torque per newton of command, tendon length change per radian of the reading")
for nm in ("hip_L_swing", "hip_L_stance", "knee_L_swing", "knee_L_stance", "ankle_L_swing", "ankle_L_stance"):
    a = A(nm)
    t = m.actuator_trnid[a][0]
    jn = nm.split("_")[0] + "_L"
    q, k = m.jnt_qposadr[J(jn)], m.jnt_dofadr[J(jn)]
    pose()
    l0 = float(d.ten_length[t])
    d.qpos[q] += 0.01
    mujoco.mj_kinematics(m, d)
    dl = (float(d.ten_length[t]) - l0) / 0.01
    pose()
    d.ctrl[a] = 1.0
    mujoco.mj_forward(m, d)
    print("  %-15s torque per newton %+.4f  length change per radian %+.4f  engine ten_J %+.4f" % (
        nm, d.qfrc_actuator[k], dl, d.ten_J[t, k]))
