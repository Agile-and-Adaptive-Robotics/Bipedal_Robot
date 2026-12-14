r"""Model settings under the strongest muscle action: every muscle at its ceiling for 1 s in air (trunk welded), no circuit.
Reports how far each joint passes its limit and compares the settings with MuJoCo's defaults and with the capped toe damping
of the earlier port. A stress test of the model, not a gait result.

    D:\Anaconda\envs\myo\python.exe -I toe_limit_test.py <static run folder> <output folder>
"""
from __future__ import annotations

import io
import json
import math
import os
import re
import sys

import numpy as np

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mujoco  # noqa: E402
from animatlab_muscle import AnimatlabMuscles  # noqa: E402

STATIC, OUT = sys.argv[1], sys.argv[2]
RES = json.load(open(os.path.join(STATIC, "results.json"), encoding="utf-8"))
TAB = json.load(open(os.path.join(HERE, "w2l_li_muscles.json"), encoding="utf-8"))["muscles"]
SRC = open(os.path.join(HERE, "w2l_li.xml"), encoding="utf-8").read()
J = lambda mm, n: mujoco.mj_name2id(mm, mujoco.mjtObj.mjOBJ_JOINT, n)   # noqa: E731
JOINTS = ("hip_L", "knee_L", "ankle_L", "toe_L", "hip_R", "knee_R", "ankle_R", "toe_R")

m1 = mujoco.MjModel.from_xml_path(os.path.join(HERE, "w2l_li.xml"))
d0 = mujoco.MjData(m1)
d0.qpos[:] = 0.0
d0.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]
for jn, deg in RES["reference_q_deg"].items():
    d0.qpos[m1.jnt_qposadr[J(m1, jn)]] = math.radians(deg)
mujoco.mj_kinematics(m1, d0)
POS = d0.qpos[:3].copy()
AIR = re.sub(r'[ \t]*<freejoint name="root"/>\s*\n', "", SRC, count=1)
AIR = re.sub(r'[ \t]*<keyframe>.*?</keyframe>\s*\n?', "", AIR, flags=re.S, count=1)
AIR = re.sub(r'<body name="Root" pos="[^"]*" quat="[^"]*">',
             '<body name="Root" pos="%.6f %.6f %.6f" quat="0.70710678 0.70710678 0 0">' % (POS[0], POS[1], POS[2] + 0.30), AIR, count=1)
assert "freejoint" not in AIR and "keyframe" not in AIR


def variant(limits, toe_damp):
    x = re.sub(r' solreflimit="[^"]*" solimplimit="[^"]*"', "", AIR)
    x, n = re.subn(r'(name="t_(?:Body_11|toe_R_spring)" stiffness="16000" damping=")[\d.]+', lambda mo: mo.group(1) + ("%g" % toe_damp), x)
    assert n == 2, n
    if limits:
        assert x.count('limited="true"') == 6
        x = x.replace('limited="true"', 'limited="true" solreflimit="0.002 1" solimplimit="0.95 0.999 0.001 0.5 2"')
    return x


lines = []
P = lambda s="": (lines.append(s), print(s))
P("Every muscle at its ceiling from the first step for 1 s, trunk welded at standing height plus 0.30 m (air). Largest passage of a joint past its limit:")
res_all = {}
for name, limits, toe_damp in (("as built: limit time constant 2 ms, toe damping 20000 N s/m", True, 20000.0),
                               ("MuJoCo default limits, toe damping 20000", False, 20000.0),
                               ("limit time constant 2 ms, toe damping 172 N s/m (the cap of the earlier port)", True, 172.0)):
    m = mujoco.MjModel.from_xml_string(variant(limits, toe_damp))
    d = mujoco.MjData(m)
    d.qpos[:] = 0.0
    for jn, deg in RES["reference_q_deg"].items():
        d.qpos[m.jnt_qposadr[J(m, jn)]] = math.radians(deg)
    mujoco.mj_forward(m, d)
    mu = AnimatlabMuscles(m, TAB, mode="linear")
    stim = np.ones(len(mu.names))
    qa = np.array([m.jnt_qposadr[J(m, j)] for j in JOINTS])
    da = np.array([m.jnt_dofadr[J(m, j)] for j in JOINTS])
    lo = np.full(len(JOINTS), np.inf)
    hi = np.full(len(JOINTS), -np.inf)
    vmax = np.zeros(len(JOINTS))
    bad = None
    for i in range(1000):
        mujoco.mj_fwdPosition(m, d)
        mu.apply(d, stim, 0.001)
        mujoco.mj_step(m, d)
        if not np.isfinite(d.qpos).all():
            bad = i * 0.001
            break
        q = np.degrees(d.qpos[qa])
        lo, hi = np.minimum(lo, q), np.maximum(hi, q)
        vmax = np.maximum(vmax, np.abs(d.qvel[da]))
    P("\n%s" % name)
    P("  finite: %s%s" % ("no" if bad else "yes", "" if bad is None else " (non-finite at %.3f s)" % bad))
    res_all[name] = {}
    if bad is None:
        lim = {j: np.degrees(m.jnt_range[J(m, j)]) for j in JOINTS if m.jnt_limited[J(m, j)]}
        for k, j in enumerate(JOINTS):
            s = ""
            if j in lim:
                s = "; limit %.1f to %.1f, passed by %.2f and %.2f deg" % (lim[j][0], lim[j][1], max(lim[j][0] - lo[k], 0.0), max(hi[k] - lim[j][1], 0.0))
                res_all[name][j] = [max(lim[j][0] - lo[k], 0.0), max(hi[k] - lim[j][1], 0.0), float(vmax[k])]
            P("    %-8s %+8.2f to %+8.2f deg, largest speed %7.1f rad/s%s" % (j, lo[k], hi[k], vmax[k], s))
os.makedirs(OUT, exist_ok=True)
json.dump(res_all, open(os.path.join(OUT, "toe_limit_test.json"), "w", encoding="utf-8"), indent=1)
open(os.path.join(OUT, "toe_limit_test.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
