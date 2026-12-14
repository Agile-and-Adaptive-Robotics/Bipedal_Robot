r"""Checks of the corrected model before anything is tuned. Static evaluations and the muscle equation only; the
body is never stepped forward in time here. Writes verify_model.json and verify_model.txt to the folder given.

    D:\Anaconda\envs\myo\python.exe -I verify_w2l_li_model.py <output folder> <li_statics results.json> <T1_muscles.csv> <port xml>

V0  structure: names, masses, joint axes against the port file of record, box sizes against Li's project, keyframe.
V1  standing posture of the static analysis, every muscle at its ceiling: length, tension, moment arm and torque of
    each muscle against the static analysis; joint capacity in each direction against its table; the torque the engine
    delivers through the muscle motors against the same pull (until 2026-12-13 this check expected the opposite sign
    and passed while the motors pushed instead of pulling).
V2  the muscle equation: one explicit Euler step at 1 ms against a fine Runge-Kutta integration of the same equation.
V3  (not here) the model standing under time stepping: run_w2l_li.py, stage 3.
V4  with the posture held fixed, tensions settle to the closed-form limit of the equation.
"""
from __future__ import annotations

import csv
import io
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

import mujoco  # noqa: E402
from animatlab_muscle import AnimatlabMuscles, euler_step, limit_tension, sigmoid  # noqa: E402

OUT = sys.argv[1]
RES = json.load(open(sys.argv[2], encoding="utf-8"))
T1 = {r["muscle"]: r for r in csv.DictReader(open(sys.argv[3], encoding="utf-8"))}
TAB = json.load(open(os.path.join(HERE, "w2l_li_muscles.json"), encoding="utf-8"))
m = mujoco.MjModel.from_xml_path(os.path.join(HERE, "w2l_li.xml"))
d = mujoco.MjData(m)
name = lambda et, i: mujoco.mj_id2name(m, et, i) or ""
J = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)
B = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_BODY, n)
R = {"model": "w2l_li.xml", "timestep_s": m.opt.timestep, "gravity": m.opt.gravity.tolist()}
say = []
P = lambda s="": (say.append(s), print(s))
P("Checks of the corrected model (static only; nothing stepped forward in time)")

# ------------------------------------------------------------------------------ V0
import math  # noqa: E402

port = mujoco.MjModel.from_xml_path(sys.argv[4])
R["V0"] = {"mass_kg": float(m.body_mass.sum()), "nbody": m.nbody, "njnt": m.njnt, "nu": m.nu, "ntendon": m.ntendon}
P("\nV0 structure and geometry, compared with the port file in the world frame")
P("  mass %.4f kg (port %.4f kg); bodies %d, joints %d, motors %d, tendons %d, step %g s; gravity here %s" % (
    R["V0"]["mass_kg"], port.body_mass.sum(), m.nbody, m.njnt, m.nu, m.ntendon, m.opt.timestep, m.opt.gravity.tolist()))
DISTAL = {"hip": "knee", "knee": "ankle", "ankle": "toe"}


def pose(model, here, turn=None):
    """Every hinge at zero, the trunk upright at the origin; one hinge turned by +1 degree when asked."""
    dd = mujoco.MjData(model)
    dd.qpos[:] = 0.0
    dd.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0] if here else [1.0, 0.0, 0.0, 0.0]      # trunk upright in each file's own frame
    if turn:
        j = mujoco.mj_name2id(model, mujoco.mjtObj.mjOBJ_JOINT, turn + "_L")
        dd.qpos[model.jnt_qposadr[j]] = math.radians(1.0)
    mujoco.mj_kinematics(model, dd)
    return dd


def box_corners(model, dd, g):
    Rm = dd.geom_xmat[g].reshape(3, 3)
    return np.array([dd.geom_xpos[g] + Rm @ (np.array([a, b, c]) * model.geom_size[g]) for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)])


dh, dp = pose(m, True), pose(port, False)
cmp_j = {}
for j in range(m.njnt):
    if m.jnt_type[j] != mujoco.mjtJoint.mjJNT_HINGE:
        continue
    n = name(mujoco.mjtObj.mjOBJ_JOINT, j)
    pj = mujoco.mj_name2id(port, mujoco.mjtObj.mjOBJ_JOINT, n)
    part = n.split("_")[0]
    sense = None
    if part in DISTAL and n.endswith("_L"):
        j2 = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, DISTAL[part] + "_L")
        p2 = mujoco.mj_name2id(port, mujoco.mjtObj.mjOBJ_JOINT, DISTAL[part] + "_L")
        v_here = pose(m, True, part).xanchor[j2] - dh.xanchor[j2]
        v_port = pose(port, False, part).xanchor[p2] - dp.xanchor[p2]
        sense = float(v_here @ v_port / (np.linalg.norm(v_here) * np.linalg.norm(v_port)))
    cmp_j[n] = {"anchor_difference_m": (dh.xanchor[j] - dp.xanchor[pj]).tolist(), "anchor_difference_norm_m": float(np.linalg.norm(dh.xanchor[j] - dp.xanchor[pj])),
                "axis_dot": float(dh.xaxis[j] @ dp.xaxis[pj]), "limits_here_deg": np.degrees(m.jnt_range[j]).tolist(),
                "limits_port_deg": np.degrees(port.jnt_range[pj]).tolist(), "same_sense_as_here_when_turned_1deg": sense,
                "damping_here": float(m.dof_damping[m.jnt_dofadr[j]]), "damping_port": float(port.dof_damping[port.jnt_dofadr[pj]])}
R["V0"]["joints_world"] = cmp_j
P("  Joint anchors and axes with every joint at zero and the trunk upright (differences: this model minus the port):")
for n, v in cmp_j.items():
    sg = "" if v["same_sense_as_here_when_turned_1deg"] is None else ("; a positive turn moves the limb the same way" if v["same_sense_as_here_when_turned_1deg"] > 0.9
                                                                      else "; a positive turn moves the limb the OPPOSITE way")
    P("    %-8s anchor differs by (%+.4f, %+.4f, %+.4f) m, %.1f mm; axis dot %+.3f; limits here %+.0f to %+.0f, port %+.0f to %+.0f deg%s; damping here %.1f, port %.1f" % (
        n, *v["anchor_difference_m"], 1000 * v["anchor_difference_norm_m"], v["axis_dot"], *v["limits_here_deg"], *v["limits_port_deg"], sg, v["damping_here"], v["damping_port"]))
cmp_b = {}
P("  Box extents along the world axes (fore-aft, lateral, up) with every joint at zero and the trunk upright:")
for g in range(m.ngeom):
    n = name(mujoco.mjtObj.mjOBJ_GEOM, g)
    if m.geom_type[g] != mujoco.mjtGeom.mjGEOM_BOX:
        continue
    pg = mujoco.mj_name2id(port, mujoco.mjtObj.mjOBJ_GEOM, n)
    eh, ep = box_corners(m, dh, g).ptp(0), box_corners(port, dp, pg).ptp(0)
    cmp_b[n] = {"extent_here_m": eh.tolist(), "extent_port_m": ep.tolist()}
    P("    %-16s here %.3f x %.3f x %.3f m, port %.3f x %.3f x %.3f m" % (n, *eh, *ep))
R["V0"]["boxes_world"] = cmp_b
P("  names equal to the port: bodies %s, joints %s, sites %s" % (
    all(mujoco.mj_name2id(port, mujoco.mjtObj.mjOBJ_BODY, name(mujoco.mjtObj.mjOBJ_BODY, b)) >= 0 for b in range(1, m.nbody)),
    set(name(mujoco.mjtObj.mjOBJ_JOINT, j) for j in range(m.njnt)) == set(name(mujoco.mjtObj.mjOBJ_JOINT, j) for j in range(port.njnt)),
    all(mujoco.mj_name2id(port, mujoco.mjtObj.mjOBJ_SITE, name(mujoco.mjtObj.mjOBJ_SITE, s)) >= 0 for s in range(m.nsite))))

q = RES["reference_q_deg"]
d.qpos[:] = 0.0
d.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]   # trunk upright: its local y axis along world z (as in the static analysis)
for jn, deg in q.items():
    d.qpos[m.jnt_qposadr[J(jn)]] = np.radians(deg)
mujoco.mj_kinematics(m, d)
lo = np.inf
for g in range(m.ngeom):
    if m.geom_type[g] == mujoco.mjtGeom.mjGEOM_BOX and any(s in name(mujoco.mjtObj.mjOBJ_GEOM, g).lower() for s in ("foot", "toe")):
        Rm, h = d.geom_xmat[g].reshape(3, 3), m.geom_size[g]
        lo = min([lo] + [float((d.geom_xpos[g] + Rm @ np.array([sx * h[0], sy * h[1], sz * h[2]]))[2])
                         for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)])
d.qpos[2] -= lo
mujoco.mj_forward(m, d)
mu = AnimatlabMuscles(m, TAB["muscles"], mode="vm")
L = d.ten_length[mu.ten]
act = mu.activation(np.full(len(mu.names), 1.0))               # every muscle at its ceiling
T = limit_tension(L, act, mu.Kse, mu.Kpe, mu.L0, mu.Lw, mu.Tmax)
d.ctrl[:] = 0.0
d.ctrl[mu.act] = T
mujoco.mj_forward(m, d)
P("\nV1 standing posture of the static analysis, every muscle at its ceiling")
P("  posture (joint readings, degrees): " + ", ".join("%s %.2f" % (k, v) for k, v in q.items()))
P("  weight %.4f m above the lowest sole corner (static analysis: %.4f m above the bottom of the foot box, 5.4 mm higher)" % (
    d.subtree_com[B("Root")][2], RES["reference"]["com_height_m"]))
rows = {}
for i, n in enumerate(mu.names):
    t1 = T1[n]
    jd = m.jnt_dofadr[J(t1["joint"] + "_" + t1["side"])]
    r = -float(d.ten_J[mu.ten[i], jd])                         # the static analysis defines the arm as minus the length derivative
    rows[n] = {"L_here": float(L[i]), "L_static": float(t1["length_at_standing_m"]), "T_here": float(T[i]), "T_static": float(t1["tension_full_drive_N"]),
               "arm_here": r, "arm_static": float(t1["moment_arm_m"]), "torque_here": r * float(T[i]), "torque_static": float(t1["torque_full_drive_Nm"])}
R["V1"] = {"muscles": rows, "qpos": d.qpos.tolist()}
worst = max(abs(v["T_here"] - v["T_static"]) for v in rows.values())
wa = max(abs(v["arm_here"] - v["arm_static"]) for v in rows.values())
for n, v in rows.items():
    P("  %-15s length %.5f (static %.5f)  tension %8.2f N (static %8.2f)  arm %+.5f m (static %+.5f)  torque %+8.3f N m (static %+8.3f)" % (
        n, v["L_here"], v["L_static"], v["T_here"], v["T_static"], v["arm_here"], v["arm_static"], v["torque_here"], v["torque_static"]))
P("  largest tension difference %.3f N, largest moment-arm difference %.2e m" % (worst, wa))
gears = sorted(set(float(m.actuator_gear[a, 0]) for a in mu.act))
P("  gear of the muscle motors: %s. In MuJoCo a positive force on a tendon makes it longer, so a tension needs -1; "
  "with -1 the engine delivers to each joint the pull that the static analysis computes." % gears)
R["V1"]["actuator_gear"] = gears
cap = {}
for jn in ("hip_L", "knee_L", "ankle_L"):
    jd = m.jnt_dofadr[J(jn)]
    qf = float(d.qfrc_actuator[jd])                              # what the engine's motors deliver to this joint
    expect = sum(v["arm_static"] * v["T_static"] for n, v in rows.items() if n.split("_")[1] == "L" and n.split("_")[0] == jn.split("_")[0])   # a pull: the torque is minus the length derivative times the tension
    st = RES["reference_double"][jn]
    cap[jn] = {"mujoco_qfrc_actuator_Nm": qf, "expected_from_the_static_analysis_Nm": expect, "difference_Nm": qf - expect,
               "static_cap_a_Nm": st["cap_a"], "static_cap_a": st["cap_a_word"], "static_cap_b_Nm": st["cap_b"], "static_cap_b": st["cap_b_word"]}
    P("  %s: MuJoCo actuator torque %+8.3f N m with every muscle at its ceiling; expected from the static analysis %+8.3f; difference %.2e. "
      "Capacities there: %s %.3f, %s %.3f N m" % (jn, qf, expect, qf - expect, st["cap_a_word"], st["cap_a"], st["cap_b_word"], st["cap_b"]))
R["V1"]["joints"] = cap
R["V1"]["worst_engine_torque_difference_Nm"] = max(abs(v["difference_Nm"]) for v in cap.values())
R["V1"]["worst_tension_difference_N"] = worst
R["V1"]["worst_arm_difference_m"] = wa

# ------------------------------------------------------------------------------ V2
i = mu.names.index("ankle_L_stance")
Lfix, act_on, act_off = float(L[i]), float(act[i]), float(sigmoid(-0.07, mu.a[i], mu.b[i], mu.c[i], mu.d[i]))
dt = m.opt.timestep
T_e, tint = [], 0.0
for k in range(201):
    tint, t = euler_step(Lfix, 0.0, act_on if k else act_off, tint, mu.Kse[i], mu.Kpe[i], mu.B[i], mu.L0[i], mu.Lw[i], mu.Tmax[i], dt)
    T_e.append(t)
T_e = np.array(T_e)
f = lambda T, a: (mu.Kse[i] / mu.B[i]) * (mu.Kpe[i] * (Lfix - mu.L0[i]) - (1.0 + mu.Kpe[i] / mu.Kse[i]) * T + act_on * max(0.0, 1.0 - ((Lfix - mu.L0[i]) / mu.Lw[i]) ** 2))
T_r, tint_r = [], 0.0
h = 1e-5                                                       # fine reference integration of the same equation
for k in range(200):
    for _ in range(100):
        k1 = f(tint_r, act_on); k2 = f(tint_r + 0.5 * h * k1, act_on); k3 = f(tint_r + 0.5 * h * k2, act_on); k4 = f(tint_r + h * k3, act_on)
        tint_r += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
    T_r.append(min(max(tint_r, 0.0), mu.Tmax[i]))
T_r = np.array(T_r)
lim = float(limit_tension(np.array([Lfix]), np.array([act_on]), mu.Kse[i], mu.Kpe[i], mu.L0[i], mu.Lw[i], mu.Tmax[i])[0])
R["V2"] = {"muscle": mu.names[i], "isometric_length_m": Lfix, "resting_activation_N": act_off, "on_activation_N": act_on,
           "time_constant_ms": float(mu.B[i] / (mu.Kse[i] + mu.Kpe[i]) * 1000), "euler_at_1ms_final_N": float(T_e[-1]), "rk4_final_N": float(T_r[-1]),
           "largest_difference_N": float(np.abs(T_e[1:] - T_r).max()), "closed_form_limit_N": lim}
P("\nV2 muscle equation, %s held at %.5f m, stimulus switched to its ceiling at t = 0" % (mu.names[i], Lfix))
P("  time constant %.1f ms; after 0.2 s: Euler at 1 ms %.3f N, fine Runge-Kutta %.3f N, closed form %.3f N; largest difference %.3f N" % (
    R["V2"]["time_constant_ms"], T_e[-1], T_r[-1], lim, R["V2"]["largest_difference_N"]))

# ------------------------------------------------------------------------------ V4
mu.reset()
stim = np.full(len(mu.names), -0.07)                            # AnimatLab resting voltage of a motor neuron
for _ in range(1000):
    mujoco.mj_forward(m, d)
    mu.apply(d, stim, dt)
act_r = mu.activation(stim)
Tl = limit_tension(mu.L, act_r, mu.Kse, mu.Kpe, mu.L0, mu.Lw, mu.Tmax)
R["V4"] = {"largest_difference_from_limit_N": float(np.abs(mu.T - Tl).max()), "largest_tension_N": float(mu.T.max()),
           "resting_activation_fraction_of_ceiling": (act_r / mu.b).tolist()}
P("\nV4 posture held fixed, stimulus at -0.07 V for 1 s")
P("  resting activation %.3f to %.3f of the ceiling; largest difference from the closed-form limit %.4f N; largest tension %.2f N" % (
    min(act_r / mu.b), max(act_r / mu.b), R["V4"]["largest_difference_from_limit_N"], mu.T.max()))

os.makedirs(OUT, exist_ok=True)
json.dump(R, open(os.path.join(OUT, "verify_model.json"), "w", encoding="utf-8"), indent=1)
open(os.path.join(OUT, "verify_model.txt"), "w", encoding="utf-8").write("\n".join(say) + "\n")
print("\nwrote", os.path.join(OUT, "verify_model.txt"))
