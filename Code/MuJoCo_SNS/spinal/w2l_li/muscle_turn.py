r"""Direction test, one muscle at a time: in the air, no gravity, every other muscle slack.
Prints which way the joint reading moves and, from body positions alone, which way the anatomical angle moves.
Read only.   D:\Anaconda\envs\myo\python.exe -I muscle_turn.py <static run folder> [tension N] [ms]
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
m = mujoco.MjModel.from_xml_path(os.path.join(HERE, "w2l_li.xml"))
TAB = json.load(open(os.path.join(HERE, "w2l_li_muscles.json"), encoding="utf-8"))["muscles"]
RES = json.load(open(os.path.join(sys.argv[1], "results.json"), encoding="utf-8"))
TENSION = float(sys.argv[2]) if len(sys.argv) > 2 else 300.0
STEPS = int(round((float(sys.argv[3]) if len(sys.argv) > 3 else 10.0) / (1000.0 * m.opt.timestep)))
OBJ = mujoco.mjtObj
J = lambda n: mujoco.mj_name2id(m, OBJ.mjOBJ_JOINT, n)      # noqa: E731
A = lambda n: mujoco.mj_name2id(m, OBJ.mjOBJ_ACTUATOR, n)   # noqa: E731
d = mujoco.MjData(m)
m.opt.gravity[:] = 0.0
m.opt.disableflags |= mujoco.mjtDisableBit.mjDSBL_CONTACT      # in the air: no ground under the feet
JOINTS = ("hip_L", "knee_L", "ankle_L", "toe_L")
WORD = {"hip": "hip flexion (knee forward of the hip)", "knee": "knee flexion", "ankle": "ankle dorsiflexion (sole level = shin lean)"}
LIM = {j[:-2]: np.degrees(m.jnt_range[J(j)]).tolist() for j in JOINTS[:3]}


def pose():
    d.qpos[:] = 0.0
    d.qpos[2] = 2.0                                         # root 2 m up: the leg hangs clear of the ground plane
    d.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]
    for jn, deg in RES["reference_q_deg"].items():
        d.qpos[m.jnt_qposadr[J(jn)]] = math.radians(deg)
    d.qvel[:] = 0.0
    d.ctrl[:] = 0.0
    mujoco.mj_forward(m, d)


def angles():
    """Anatomical angles of the left leg in degrees, from body positions only (world x forward, z up)."""
    hip, knee, ank = (np.array(d.xanchor[J(n)]) for n in JOINTS[:3])
    tr = m.body_parentid[m.jnt_bodyid[J("hip_L")]]
    R = d.xmat[tr].reshape(3, 3)
    t = knee - hip                                       # hip to knee
    hip_flex = math.degrees(math.atan2(t @ R[:, 0], -(t @ R[:, 1])))      # in the trunk's frame
    a_t = math.degrees(math.atan2(t[0], -t[2]))          # thigh, forward lean of hip->knee
    s = ank - knee
    a_s = math.degrees(math.atan2(s[0], -s[2]))          # shank, forward lean of knee->ankle (negative: ankle behind the knee)
    u = knee - ank
    b = math.degrees(math.atan2(u[0], u[2]))             # shin, forward lean of ankle->knee
    f = d.xmat[m.jnt_bodyid[J("ankle_L")]].reshape(3, 3)[:, 0]   # the foot's own fore-aft axis (toward the toes), in the world
    p = math.degrees(math.atan2(f[2], f[0]))             # foot, positive toes up
    return {"hip": hip_flex, "knee": a_t - a_s, "ankle": b + p}


pose()
a0 = angles()
q0 = {j: math.degrees(d.qpos[m.jnt_qposadr[J(j)]]) for j in JOINTS}
print("no gravity, in the air, one muscle at %g N for %d ms (%d steps of %g ms); every other muscle slack" % (
    TENSION, STEPS * int(round(1000 * m.opt.timestep)), STEPS, 1000 * m.opt.timestep))
print("start: readings %s; anatomical %s" % ({k: round(v, 2) for k, v in q0.items()}, {k: round(v, 2) for k, v in a0.items()}))
print("limits:", {k: [round(v, 1) for v in LIM[k]] for k in LIM})
for r in TAB:
    name = r["name"]
    if "_L_" not in name:
        continue
    jn = name.split("_")[0] + "_L"
    key = jn[:-2]
    a = A(name)
    pose()
    d.ctrl[a] = 1.0
    mujoco.mj_forward(m, d)
    per_n = float(d.qfrc_actuator[m.jnt_dofadr[J(jn)]])
    pose()
    d.ctrl[a] = TENSION
    mujoco.mj_forward(m, d)
    force, length0 = float(d.actuator_force[a]), float(d.ten_length[m.actuator_trnid[a, 0]])
    for _ in range(STEPS):
        mujoco.mj_step(m, d)
    q1 = {j: math.degrees(d.qpos[m.jnt_qposadr[J(j)]]) for j in JOINTS}
    a1 = angles()
    length1 = float(d.ten_length[m.actuator_trnid[a, 0]])
    side = "up toward the limit %.0f" % LIM[key][1] if q1[jn] > q0[jn] else "down toward the limit %.0f" % LIM[key][0]
    anat = "increases" if a1[key] > a0[key] else "decreases"
    ends = " and ".join(s for s in (r.get("attach", ""), ) if s)
    print("%-15s engine force on the tendon %6.1f N; torque per newton on the reading %+.4f; tendon %s by %.1f mm" % (
        name, force, per_n, "shortens" if length1 < length0 else "lengthens", 1000 * abs(length1 - length0)))
    print("                reading %+.2f -> %+.2f (moves %s); %s %+.2f -> %+.2f (%s); other readings %s" % (
        q0[jn], q1[jn], side, WORD[key], a0[key], a1[key], anat,
        {j: round(q1[j] - q0[j], 2) for j in JOINTS if j != jn}))
