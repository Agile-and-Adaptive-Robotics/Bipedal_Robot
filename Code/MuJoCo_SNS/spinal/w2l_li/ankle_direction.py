r"""Which way the shin leans for each ankle reading, read from the model itself, and which ankle muscle is in front.
    D:\Anaconda\envs\myo\python.exe -I ankle_direction.py <static run folder>
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace") if False else sys.stdout
import io  # noqa: E402
import mujoco  # noqa: E402

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
m = mujoco.MjModel.from_xml_path(os.path.join(HERE, "w2l_li.xml"))
RES = json.load(open(os.path.join(sys.argv[1], "results.json"), encoding="utf-8"))
J = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)   # noqa: E731
G = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_GEOM, n)   # noqa: E731
S = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_SITE, n)   # noqa: E731
d = mujoco.MjData(m)
ref = RES["reference_q_deg"]
print("reference readings:", ref, "\nankle limits (deg):", np.degrees(m.jnt_range[J("ankle_L")]).tolist())
for a in (-20.0, -12.5, -6.0, -5.0):
    d.qpos[:] = 0.0
    d.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]
    for jn, deg in ref.items():
        d.qpos[m.jnt_qposadr[J(jn)]] = math.radians(a if jn.startswith("ankle") else deg)
    mujoco.mj_kinematics(m, d)
    hip, knee, ank = d.xanchor[J("hip_L")], d.xanchor[J("knee_L")], d.xanchor[J("ankle_L")]
    fwd = d.geom_xmat[G("foot_L")].reshape(3, 3)[:, 0]                # the foot's fore-aft axis in the world
    pitch = math.degrees(math.atan2(fwd[2], fwd[0]))                  # positive: toes up
    shin = knee - ank
    lean = math.degrees(math.atan2(shin[0], shin[2]))                 # positive: knee ahead of the ankle (shin leaning forward)
    half = m.geom_size[G("foot_L")][0]
    print("ankle reading %+.1f: foot pitched %+.2f deg (positive toes up); shin leans %+.2f deg (positive: knee ahead of the ankle); "
          "knee %.1f cm %s of the ankle; front attachment of the foot %.1f cm ahead of the ankle axis" % (
              a, pitch, lean, 100 * abs(shin[0]), "ahead" if shin[0] > 0 else "behind",
              100 * (d.site_xpos[S("site_foot_L_f")][0] - ank[0])))
# which muscle pulls which way: torque of each muscle in the joint's own coordinate at the reference posture, one at a time.
# The motors have gear -1 (a tension pulls), so a positive torque raises the reading: hip toward 23 (flexion), knee toward 60
# (flexion), ankle toward -5 (dorsiflexion).
d.qpos[:] = 0.0
d.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]
for jn, deg in ref.items():
    d.qpos[m.jnt_qposadr[J(jn)]] = math.radians(deg)
mujoco.mj_forward(m, d)
for a in ("ankle_L_swing", "ankle_L_stance", "hip_L_swing", "hip_L_stance", "knee_L_swing", "knee_L_stance"):
    d.ctrl[:] = 0.0
    d.ctrl[mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_ACTUATOR, a)] = 1.0
    mujoco.mj_forward(m, d)
    dof = m.jnt_dofadr[J(a.split("_")[0] + "_L")]
    print("%-15s alone at 1 N: joint torque %+.4f in the joint's coordinate (the reading rises when positive)%s" % (
        a, d.qfrc_actuator[dof],
        "" if not a.startswith("ankle") else "; attachment on the foot %.1f cm ahead of the ankle axis" % (
            100 * (d.site_xpos[S("site_foot_L_f" if "swing" in a else "site_foot_L_b")][0] - d.xanchor[J("ankle_L")][0]))))
