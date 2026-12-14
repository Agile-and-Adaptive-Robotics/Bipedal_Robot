r"""World positions of the ends of each ankle, knee and hip muscle relative to the joint axis, and the moment of its pull.
Read only.   D:\Anaconda\envs\myo\python.exe -I muscle_ends.py <static run folder>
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
J = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)   # noqa: E731
T = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_TENDON, n)  # noqa: E731
d = mujoco.MjData(m)
d.qpos[:] = 0.0
d.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]
for jn, deg in RES["reference_q_deg"].items():
    d.qpos[m.jnt_qposadr[J(jn)]] = math.radians(deg)
mujoco.mj_forward(m, d)
LIM = {j: np.degrees(m.jnt_range[J(j)]).tolist() for j in ("hip_L", "knee_L", "ankle_L")}
print("reference readings:", {k: round(v, 2) for k, v in RES["reference_q_deg"].items() if k.endswith("_L")})
print("limits:", LIM)
print("world frame: x forward, z up. For each left muscle: ends relative to its joint axis (cm, ahead / above), length, and the turn it gives.")
for r in TAB:
    if "_L_" not in r["name"]:
        continue
    jn = r["name"].split("_")[0] + "_L"
    ax = d.xanchor[J(jn)]
    t = T(r["tendon"])
    adr, num = m.tendon_adr[t], m.tendon_num[t]
    sites = [m.wrap_objid[adr + k] for k in range(num) if m.wrap_type[adr + k] == mujoco.mjtWrap.mjWRAP_SITE]
    p = [d.site_xpos[s] for s in sites]
    ends = "  ->  ".join("(%+.1f ahead, %+.1f above)" % (100 * (q[0] - ax[0]), 100 * (q[2] - ax[2])) for q in p)
    # turn of the distal end (last site) about the axis when the muscle shortens: pull of the last site toward the previous one
    f = p[-2] - p[-1]
    f = f / np.linalg.norm(f)
    mom = np.cross(p[-1] - ax, f)
    lever = float(d.ten_J[t, m.jnt_dofadr[J(jn)]])       # d(length)/d(reading), m per radian; the joint torque is T times this
    toward = "shortens as the reading rises, so its tension turns the joint toward %.0f" % LIM[jn][1] if lever < 0 \
        else "shortens as the reading falls, so its tension turns the joint toward %.0f" % LIM[jn][0]
    print("  %-15s ends relative to the %s axis: %s   length %.3f m; dL/dreading %+.4f m/rad; it %s" % (
        r["name"], jn, ends, d.ten_length[t], lever, toward))
hip, knee, ank = d.xanchor[J("hip_L")], d.xanchor[J("knee_L")], d.xanchor[J("ankle_L")]
print("knee relative to the ankle: %+.1f cm ahead; hip relative to the knee: %+.1f cm ahead" % (100 * (knee[0] - ank[0]), 100 * (hip[0] - knee[0])))
