r"""Step the first milliseconds of the standing test and print everything, to find what diverges. Scratch.

    D:\Anaconda\envs\myo\python.exe -I dbg_stand.py <static run folder> [steps] [drive volts]
"""
import io
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
import mujoco  # noqa: E402
from animatlab_muscle import AnimatlabMuscles  # noqa: E402

RES = json.load(open(os.path.join(sys.argv[1], "results.json"), encoding="utf-8"))
N = int(sys.argv[2]) if len(sys.argv) > 2 else 12
DRIVE = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
TAB = json.load(open(os.path.join(HERE, "w2l_li_muscles.json"), encoding="utf-8"))["muscles"]
m = mujoco.MjModel.from_xml_path(os.path.join(HERE, "w2l_li.xml"))
INTEG = sys.argv[4] if len(sys.argv) > 4 else "Euler"
m.opt.integrator = {"Euler": mujoco.mjtIntegrator.mjINT_EULER, "implicit": mujoco.mjtIntegrator.mjINT_IMPLICIT,
                    "implicitfast": mujoco.mjtIntegrator.mjINT_IMPLICITFAST}[INTEG]
print("integrator", INTEG)
d = mujoco.MjData(m)
J = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)   # noqa: E731
JOINTS = ("hip_L", "knee_L", "ankle_L", "toe_L", "hip_R", "knee_R", "ankle_R", "toe_R")
print("joint dofs:", {j: m.jnt_dofadr[J(j)] for j in JOINTS})
d.qpos[:] = 0.0
d.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]
for jn, deg in RES["reference_q_deg"].items():
    d.qpos[m.jnt_qposadr[J(jn)]] = math.radians(deg)
mujoco.mj_kinematics(m, d)
pads = [g for g in range(m.ngeom) if "contact" in (mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_GEOM, g) or "")]
lo = min(float((d.geom_xpos[g] + d.geom_xmat[g].reshape(3, 3) @ (np.array([a, b, k]) * m.geom_size[g]))[2]) for g in pads for a in (-1, 1) for b in (-1, 1) for k in (-1, 1))
d.qpos[2] += 0.001 - lo
mu = AnimatlabMuscles(m, TAB, mode="vm")
stim = np.full(len(mu.names), DRIVE)
mujoco.mj_forward(m, d)
print("ten_J shape", d.ten_J.shape, "ten_length", np.round(d.ten_length, 4))
print("tendon stiffness", m.tendon_stiffness, "tendon damping", m.tendon_damping, "tendon springlength", m.tendon_lengthspring)
for i in range(N):
    mujoco.mj_fwdPosition(m, d)
    T = mu.apply(d, stim, 0.001)
    mujoco.mj_forward(m, d)                      # without any rail: see what the muscles alone do
    qacc = d.qacc.copy()
    biggest = np.argsort(-np.abs(qacc))[:3]
    print("step %d: |qacc| largest %.3e at dof %s; qvel largest %.3f; ten_velocity %s; tension %s; passive tendon force %s; ncon %d; ten_length %s" % (
        i, np.abs(qacc).max(), [(int(k), "%.2e" % qacc[k]) for k in biggest], np.abs(d.qvel).max(),
        np.round(d.ten_velocity, 3), np.round(T, 0), np.round(d.ten_force if hasattr(d, "ten_force") else [0] * m.ntendon, 0), d.ncon, np.round(d.ten_length[[mu.ten[k] for k in (0, 3, 4, 10)]], 4)))
    mujoco.mj_step(m, d)
    if not np.isfinite(d.qpos).all():
        print("non-finite after step", i)
        break
