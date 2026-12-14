r"""How far the joint limits of the corrected model give way. Static pushes and impacts on the air variant (trunk welded);
no circuit. Read only on the model; results go to the output folder given.

  A  steady torque toward the limit, increasing in steps: the joint angle after 0.5 s at each torque.
  B  impact: the joint starts inside its range with an angular speed toward the limit, no muscle force: largest passage.
Two settings are compared: the limits as the model file has them, and limits set to Li's stiffness.

    D:\Anaconda\envs\myo\python.exe -I limit_give.py <output folder> <static run folder>
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

import io  # noqa: E402
import mujoco  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, STATIC = sys.argv[1], sys.argv[2]
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
m = mujoco.MjModel.from_xml_path(os.path.join(HERE, "w2l_li.xml"))
RES = json.load(open(os.path.join(STATIC, "results.json"), encoding="utf-8"))
J = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)   # noqa: E731
lines = []
P = lambda s="": lines.append(s)
JOINTS = ("hip_L", "knee_L", "ankle_L")
LIM = {j: np.degrees(m.jnt_range[J(j)]) for j in JOINTS}
Q = RES["reference_q_deg"]
DT = m.opt.timestep


def model_withLimits(solref, solimp):
    mm = mujoco.MjModel.from_xml_path(os.path.join(HERE, "w2l_li.xml"))
    mm.jnt_solref[:] = solref
    mm.jnt_solimp[:] = solimp
    mm.opt.gravity[:] = 0.0                                # no weight: only the applied torque acts
    return mm


def hold(d, z0):
    """Keep the trunk where it is (no weight, no muscle): a damper on its six coordinates."""
    d.xfrc_applied[0, :3] = 20000.0 * (np.array([0.0, 0.0, z0]) - d.xpos[0]) - 400.0 * d.cvel[0, :3]
    d.xfrc_applied[0, 3:] = -400.0 * d.cvel[0, 3:]


def pose(mm):
    dd = mujoco.MjData(mm)
    dd.qpos[:] = 0.0
    dd.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]
    for jn, deg in Q.items():
        dd.qpos[mm.jnt_qposadr[J(jn)]] = math.radians(deg)
    return dd


SETTINGS = {"model file (MuJoCo defaults)": (m.jnt_solref[0].copy(), m.jnt_solimp[0].copy()),
            "time constant 2 ms, damping ratio 1": (np.array([0.002, 1.0]), np.array([0.95, 0.999, 0.001, 0.5, 2.0])),
            "time constant 2 ms, damping ratio 20": (np.array([0.002, 20.0]), np.array([0.95, 0.999, 0.001, 0.5, 2.0])),
            "time constant 1 ms, damping ratio 20": (np.array([0.001, 20.0]), np.array([0.95, 0.9999, 0.001, 0.5, 2.0]))}
P("Joint limits of w2l_li.xml: " + "; ".join("%s %.1f to %.1f deg" % (j, *LIM[j]) for j in JOINTS))
P("Default solver settings of the file: solref %s, solimp %s" % (m.jnt_solref[0].tolist(), [float(x) for x in m.jnt_solimp[0]]))
out = {}
for name, (solref, solimp) in SETTINGS.items():
    mm = model_withLimits(solref, solimp)
    P("\n%s" % name)
    out[name] = {}
    for jn in JOINTS:
        dof, adr = mm.jnt_dofadr[J(jn)], mm.jnt_qposadr[J(jn)]
        lo, hi = LIM[jn]
        res = {}
        for side, edge, sign in (("lower", lo, -1.0), ("upper", hi, 1.0)):
            # A: steady torque toward the limit
            giveA = []
            for tq in (1.0, 10.0, 40.0, 80.0):
                d = pose(mm)
                d.qpos[adr] = math.radians(edge - sign * 0.5)
                mujoco.mj_forward(mm, d)
                z0 = float(d.xpos[0][2])
                for _ in range(500):
                    d.xfrc_applied[:] = 0.0
                    d.qfrc_applied[:] = 0.0
                    d.qfrc_applied[dof] = sign * tq
                    hold(d, z0)
                    mujoco.mj_step(mm, d)
                giveA.append((tq, sign * (math.degrees(d.qpos[adr]) - edge)))
            res[side] = {"steady_give_deg": giveA}
            # B: impact at 15 rad/s and at 50 rad/s toward the limit, no torque
            for speed in (15.0, 50.0):
                d = pose(mm)
                d.qpos[adr] = math.radians(edge - sign * 3.0)
                d.qvel[:] = 0.0
                d.qvel[dof] = sign * speed
                mujoco.mj_forward(mm, d)
                z0 = float(d.xpos[0][2])
                worst = 0.0
                for _ in range(500):
                    d.xfrc_applied[:] = 0.0
                    d.qfrc_applied[:] = 0.0
                    hold(d, z0)
                    mujoco.mj_step(mm, d)
                    worst = max(worst, sign * (math.degrees(d.qpos[adr]) - edge))
                res[side]["impact_give_deg_%d" % int(speed)] = worst
                res[side]["end_deg_%d" % int(speed)] = math.degrees(d.qpos[adr])
        out[name][jn] = res
        for side, word in (("lower", "lower"), ("upper", "upper")):
            P("  %-8s %s limit: steady torque 1/10/40/80 N m gives way %s deg; impact at 15 rad/s passes %6.2f deg, at 50 rad/s %6.2f deg" % (
                jn, word, "/".join("%6.2f" % g for _, g in res[side]["steady_give_deg"]), res[side]["impact_give_deg_15"], res[side]["impact_give_deg_50"]))
os.makedirs(OUT, exist_ok=True)
json.dump({"joints_deg": {j: LIM[j].tolist() for j in JOINTS}, "settings": {k: {"solref": [float(x) for x in v[0]], "solimp": [float(x) for x in v[1]]} for k, v in SETTINGS.items()},
           "results": out}, open(os.path.join(OUT, "limit_give.json"), "w", encoding="utf-8"), indent=1)
open(os.path.join(OUT, "limit_give.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
