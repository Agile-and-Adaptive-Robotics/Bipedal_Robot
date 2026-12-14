r"""Standing under time stepping on Li's body, with constant drive to every muscle (co-contraction first).

This is the standing check before anything is tuned (curriculum stage 3 without a controller). Nothing is optimized here:
every muscle receives one constant stimulus for the whole run, the legs carry the full weight, and the trunk is held in a
sideways rail only. It answers one question: can this body stand at all when its muscles are driven hard?

Model: w2l_li.xml (Li's project file with every local coordinate kept) and w2l_li_muscles.json, both made by
make_w2l_li_model.py. The muscle tension comes from AnimatLab's equation at every physics step (animatlab_muscle.py).
No joint damping stand-in and no widened ankle range, unlike the earlier port runner.

Sideways rail: a force on the trunk against lateral motion, roll, and yaw only (a spring and damper on those three
coordinates). It applies no vertical and no fore-aft force, so it can carry no weight. Its force is logged.

Start: the standing posture of the static analysis (results.json of the run on this model), sole 1 mm above the ground,
muscle tension zero (as AnimatLab starts). A run ends when the trunk has dropped 10 cm below its start height or the
duration is over.

    D:\Anaconda\envs\myo\python.exe -I stand_w2l_li.py <output folder> <static run folder> <drive in volts, comma separated> [duration s]

Writes stand_<drive>_V.npz, stand_summary.json and stand_report.txt in the output folder.
"""
from __future__ import annotations

import csv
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

OUT, STATIC = sys.argv[1], sys.argv[2]
DRIVES = sys.argv[3].split(",")                # volts, or the word "postural" (see postural_stimulus)
DUR = float(sys.argv[4]) if len(sys.argv) > 4 else 20.0
RAIL_K_Y, RAIL_K_R = 2000.0, 200.0          # N/m and N m/rad of the sideways rail
DROP_END = 0.10                             # m of trunk drop that ends a run
RES = json.load(open(os.path.join(STATIC, "results.json"), encoding="utf-8"))
assert RES["sources"]["body_xml"].endswith("w2l_li.xml"), "the standing posture must come from the run on w2l_li.xml"
TAB = json.load(open(os.path.join(HERE, "w2l_li_muscles.json"), encoding="utf-8"))["muscles"]
m = mujoco.MjModel.from_xml_path(os.path.join(HERE, "w2l_li.xml"))
J = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)
B = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_BODY, n)
G = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_GEOM, n)
JOINTS = ("hip_L", "knee_L", "ankle_L", "toe_L", "hip_R", "knee_R", "ankle_R", "toe_R")
LIMITS = {j: tuple(np.degrees(m.jnt_range[J(j)])) for j in JOINTS if m.jnt_limited[J(j)]}
# the two legs do not collide with each other; everything collides with the ground (the convention of the earlier runner)
for names, ct in ((("femur_L", "tibia_L", "foot_L", "toe_L", "foot_L_contact", "toe_L_contact"), 1),
                  (("femur_R", "tibia_R", "foot_R", "toe_R", "foot_R_contact", "toe_R_contact"), 2),
                  (("Root", "ground"), 3)):
    for nm in names:
        g = G(nm)
        if g >= 0:
            m.geom_contype[g], m.geom_conaffinity[g] = ct, ct
ROOT, GROUND = B("Root"), G("ground")
MASS = float(m.body_mass.sum())
W = MASS * 9.8
I_TRUNK = 1.5                               # kg m^2, rough inertia of the trunk about a horizontal or a vertical axis
C_Y, C_R = 2.0 * math.sqrt(RAIL_K_Y * MASS), 2.0 * math.sqrt(RAIL_K_R * I_TRUNK)
DT = m.opt.timestep
say = []
P = lambda s="": (say.append(s), print(s))


def quat_to_mat(q):
    R = np.zeros(9)
    mujoco.mju_quat2Mat(R, q)
    return R.reshape(3, 3)


def trunk_angles(R):
    """Roll about the fore-aft axis and yaw about the vertical, radians, from the trunk's up axis and fore-aft axis.
    The world is z up; the trunk's up axis is its local y axis. Roll is the tilt of the up axis toward +y."""
    up, fwd = R[:, 1], R[:, 0]
    return math.atan2(up[1], up[2]), math.atan2(fwd[1], fwd[0])


def trunk_velocity(d):
    """Linear and angular velocity of the trunk along the world axes. For a free joint MuJoCo gives the linear velocity
    in the world and the angular velocity in the trunk's own frame, so the latter is turned into the world frame here."""
    R = d.xmat[ROOT].reshape(3, 3)
    return d.qvel[0:3].copy(), R @ d.qvel[3:6]


def start_pose():
    d = mujoco.MjData(m)
    d.qpos[:] = 0.0
    d.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]            # trunk upright
    for jn, deg in RES["reference_q_deg"].items():
        d.qpos[m.jnt_qposadr[J(jn)]] = math.radians(deg)
    d.qpos[1] = -0.5 * (RES["body"]["ankle_lateral_m"][0] + RES["body"]["ankle_lateral_m"][1])   # centered between the ankles
    mujoco.mj_kinematics(m, d)
    pads = [g for g in range(m.ngeom) if "contact" in (mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_GEOM, g) or "")]
    lo = min(float((d.geom_xpos[g] + d.geom_xmat[g].reshape(3, 3) @ (np.array([a, b, c]) * m.geom_size[g]))[2])
             for g in pads for a in (-1, 1) for b in (-1, 1) for c in (-1, 1))
    d.qpos[2] += 0.001 - lo
    return d


def lowest_clearance(d):
    pads = [g for g in range(m.ngeom) if "contact" in (mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_GEOM, g) or "")]
    return min(float((d.geom_xpos[g] + d.geom_xmat[g].reshape(3, 3) @ (np.array([a, b, c]) * m.geom_size[g]))[2])
               for g in pads for a in (-1, 1) for b in (-1, 1) for c in (-1, 1))


GROUND = G("ground")
FOOT_GEOMS = {s: {g for g in (G("foot_" + s), G("toe_" + s), G("foot_%s_contact" % s), G("toe_%s_contact" % s)) if g >= 0} for s in ("L", "R")}


def foot_loads(d):
    """Vertical force in newtons that the ground presses on the foot and toe geoms of each side (positive up), and the
    vertical force on every other part of the body that touches the ground. The contact normal runs from geom1 to geom2."""
    out, res, other = {"L": 0.0, "R": 0.0}, np.zeros(6), 0.0
    for i in range(d.ncon):
        c = d.contact[i]
        if c.geom1 == GROUND:
            body, s = c.geom2, 1.0            # normal points from the ground into the body: the body is pushed along it
        elif c.geom2 == GROUND:
            body, s = c.geom1, -1.0           # normal points from the body into the ground: the body is pushed against it
        else:
            continue
        mujoco.mj_contactForce(m, d, i, res)
        fz = s * float(c.frame[2]) * float(res[0])
        if body in FOOT_GEOMS["L"]:
            out["L"] += fz
        elif body in FOOT_GEOMS["R"]:
            out["R"] += fz
        else:
            other += fz
    return out["L"], out["R"], other


def postural_stimulus(mu):
    """Constant stimulus of each muscle for standing with the largest co-contraction that gives every joint exactly the
    torque it needs on two feet. For each joint the muscle that pulls the way the joint needs is at full drive and its
    antagonist at the fraction that makes the net torque equal to the torque needed; where that fraction would exceed
    one, the antagonist is at full drive and the other at the fraction that does it. Values of the left leg of the static
    run are used for both legs. No search: one formula and the static table."""
    t1 = list(csv.DictReader(open(os.path.join(STATIC, "tables", "T1_muscles.csv"), encoding="utf-8")))
    stim = np.full(len(mu.names), -0.070)
    said = []
    for joint, word in (("hip", "extension"), ("knee", "extension"), ("ankle", "plantarflexion")):
        need = RES["reference_double"][joint + "_L"]["need"]
        ag = [r for r in t1 if r["joint"] == joint and r["side"] == "L" and r["pulls_toward"] == word][0]
        an = [r for r in t1 if r["joint"] == joint and r["side"] == "L" and r["pulls_toward"] != word][0]
        a_full, b_full = abs(float(ag["torque_full_drive_Nm"])), abs(float(an["torque_full_drive_Nm"]))
        if a_full - need <= b_full:
            f_ag, f_an = 1.0, (a_full - need) / b_full
        else:
            f_an, f_ag = 1.0, (b_full + need) / a_full
        for r, f in ((ag, f_ag), (an, f_an)):
            for side in ("L", "R"):
                i = mu.names.index(r["muscle"] if side == "L" else r["muscle"].replace("_L_", "_R_"))
                t_full = float(r["tension_full_drive_N"])
                passive = (mu.Kse[i] / (mu.Kse[i] + mu.Kpe[i])) * mu.Kpe[i] * (float(r["length_at_standing_m"]) - mu.L0[i])
                act = (f * t_full - passive) / (t_full - passive) * mu.b[i]      # activation that gives the fraction f of the full-drive tension
                stim[i] = 0.0 if f >= 1.0 - 1e-12 else mu.a[i] - math.log(mu.b[i] / act - 1.0) / mu.c[i]   # full drive: 0.000 V, as in the other runs
        said.append("%s: needs %.1f N m of %s; muscle that pulls that way at %.0f percent of full drive, its antagonist at %.0f percent" % (
            joint, need, word, 100 * f_ag, 100 * f_an))
    return stim, said


def run(drive):
    d = start_pose()
    d0 = mujoco.MjData(m)
    d0.qpos[:] = d.qpos
    mujoco.mj_forward(m, d0)
    z0 = float(d0.xpos[ROOT][2])
    y0 = float(d0.xpos[ROOT][1])
    mu = AnimatlabMuscles(m, TAB, mode="vm")
    postural = drive == "postural"
    stim, note = postural_stimulus(mu) if postural else (np.full(len(mu.names), float(drive)), [])
    act = mu.activation(stim)
    n = int(round(DUR / DT))
    dec = 10                                                 # log every 10 ms
    L = {k: [] for k in ("t", "root", "com", "q", "pitch", "roll", "yaw", "loadL", "loadR", "other", "rail_y", "rail_roll", "rail_yaw", "clear", "tension")}
    fell, min_clear, max_rail = None, 9.0, 0.0
    res6 = np.zeros(6)
    for i in range(n):
        t = i * DT
        mujoco.mj_fwdPosition(m, d)                          # tendon lengths and contacts of the current state
        T = mu.apply(d, stim, DT)
        R = quat_to_mat(d.xquat[ROOT])
        roll, yaw = trunk_angles(R)
        v_w, w_w = trunk_velocity(d)
        fy = -RAIL_K_Y * float(d.xpos[ROOT][1] - y0) - C_Y * float(v_w[1])
        mr = -RAIL_K_R * roll - C_R * float(w_w[0])
        my = -RAIL_K_R * yaw - C_R * float(w_w[2])
        d.xfrc_applied[:] = 0.0
        d.xfrc_applied[ROOT, 1] = fy
        d.xfrc_applied[ROOT, 3], d.xfrc_applied[ROOT, 5] = mr, my
        max_rail = max(max_rail, abs(fy))
        if i % dec == 0:
            fL, fR, fo = foot_loads(d)
            L["t"].append(t)
            L["root"].append(d.xpos[ROOT].copy())
            L["com"].append(d.subtree_com[ROOT].copy())
            L["q"].append(np.array([math.degrees(d.qpos[m.jnt_qposadr[J(j)]]) for j in JOINTS]))
            L["pitch"].append(math.degrees(math.atan2(R[0, 1], R[2, 1])))
            L["roll"].append(math.degrees(roll))
            L["yaw"].append(math.degrees(yaw))
            L["loadL"].append(fL)
            L["loadR"].append(fR)
            L["other"].append(fo)
            L["rail_y"].append(fy)
            L["rail_roll"].append(mr)
            L["rail_yaw"].append(my)
            L["clear"].append(lowest_clearance(d))
            L["tension"].append(T.copy())
        mujoco.mj_step(m, d)
        if np.any(~np.isfinite(d.qpos)):
            fell, min_clear = t, -9.0
            break
        min_clear = min(min_clear, lowest_clearance(d))
        if float(d.xpos[ROOT][2]) < z0 - DROP_END:
            fell = (i + 1) * DT
            break
    A = {k: np.array(v) for k, v in L.items()}
    T = A["t"]
    late = T >= max(T[-1] - 2.0, 0.0) if len(T) else np.zeros(0, bool)
    ank = d.xanchor[J("ankle_L")]
    q_end = A["q"][-1] if len(T) else np.full(8, np.nan)
    out = {
        "drive_V": "postural (per muscle, see note)" if postural else float(drive), "note": note, "stimulus_V": stim.tolist(),
        "activation_N_at_rest_length": act.tolist(), "duration_asked_s": DUR,
        "duration_completed_s": float(T[-1]) if len(T) else 0.0, "ended_by_drop_at_s": fell,
        "trunk_height_start_m": z0, "trunk_height_end_m": float(A["root"][-1][2]) if len(T) else float("nan"),
        "trunk_drop_end_m": float(z0 - A["root"][-1][2]) if len(T) else float("nan"),
        "trunk_pitch_end_deg": float(A["pitch"][-1]) if len(T) else float("nan"),
        "weight_point_end_m": A["com"][-1].tolist() if len(T) else None,
        "mean_load_last_2s_N": [float(A["loadL"][late].mean()), float(A["loadR"][late].mean())] if len(T) else None,
        "weight_N": W, "mean_load_over_weight": float((A["loadL"][late] + A["loadR"][late]).mean() / W) if len(T) else float("nan"),
        "other_parts_vertical_force_max_N": float(np.abs(A["other"]).max()) if len(T) else None,
        "rail_lateral_force_last_2s_N": [float(np.abs(A["rail_y"][late]).mean()), float(np.abs(A["rail_y"][late]).max())] if len(T) else None,
        "rail_lateral_force_max_N": max_rail, "rail_roll_torque_max_Nm": float(np.abs(A["rail_roll"]).max()) if len(T) else None,
        "rail_yaw_torque_max_Nm": float(np.abs(A["rail_yaw"]).max()) if len(T) else None,
        "rail_vertical_force_N": 0.0, "rail_fore_aft_force_N": 0.0,
        "joint_readings_end_deg": dict(zip(JOINTS, q_end.tolist())),
        "joint_readings_min_deg": dict(zip(JOINTS, np.nanmin(A["q"], axis=0).tolist())) if len(T) else None,
        "joint_readings_max_deg": dict(zip(JOINTS, np.nanmax(A["q"], axis=0).tolist())) if len(T) else None,
        "joint_limits_deg": LIMITS,
        "joints_that_reached_a_limit_deg": [j for j in LIMITS if len(T) and (np.nanmin(A["q"][:, JOINTS.index(j)]) <= LIMITS[j][0] + 0.05 or np.nanmax(A["q"][:, JOINTS.index(j)]) >= LIMITS[j][1] - 0.05)],
        "lowest_sole_clearance_m": min_clear, "timestep_s": DT, "mass_kg": MASS,
        "rail": {"lateral N/m": RAIL_K_Y, "lateral N s/m": C_Y, "roll and yaw N m/rad": RAIL_K_R, "roll and yaw N m s/rad": C_R},
        "start_posture_readings_deg": RES["reference_q_deg"],
    }
    np.savez(os.path.join(OUT, "stand_postural.npz" if postural else "stand_%+.3f_V.npz" % float(drive)), **A, names=np.array(mu.names), joints=np.array(JOINTS))
    return out


os.makedirs(OUT, exist_ok=True)
P("Standing on Li's body with constant drive to every muscle (co-contraction); legs carry the full weight; sideways rail only.")
P("Model w2l_li.xml, mass %.3f kg, weight %.1f N, physics step %g s. Each run: up to %.0f s, ends when the trunk drops %.0f cm." % (MASS, W, DT, DUR, DROP_END * 100))
P("Rail: lateral %.0f N/m and %.0f N s/m; roll and yaw %.0f N m/rad and %.0f N m s/rad; no vertical or fore-aft force." % (RAIL_K_Y, C_Y, RAIL_K_R, C_R))
P("Start posture (joint readings, degrees): " + ", ".join("%s %.2f" % (k, v) for k, v in RES["reference_q_deg"].items()))
allout = []
for drive in DRIVES:
    o = run(drive)
    allout.append(o)
    act = o["activation_N_at_rest_length"]
    P("")
    for line in o["note"]:
        P("  " + line)
    P("%s: muscle activation at the resting lengths %.0f to %.0f N (ceilings 500 to 1500 N)." % (
        "Postural drives, one per muscle" if drive == "postural" else "Drive %+.3f V" % float(drive), min(act), max(act)))
    P("  Ran %.2f s of %.0f s.%s" % (o["duration_completed_s"], DUR, "" if o["ended_by_drop_at_s"] is None else " ENDED BY THE DROP RULE at %.2f s." % o["ended_by_drop_at_s"]))
    P("  Trunk height %.4f m at the start, %.4f m at the end (drop %.1f mm); trunk pitch at the end %+.1f deg." % (
        o["trunk_height_start_m"], o["trunk_height_end_m"], 1000 * o["trunk_drop_end_m"], o["trunk_pitch_end_deg"]))
    P("  Load on the feet in the last 2 s: left %.1f N, right %.1f N, that is %.3f of the weight. Largest vertical force on any other part of the body: %.1f N." % (
        o["mean_load_last_2s_N"][0], o["mean_load_last_2s_N"][1], o["mean_load_over_weight"], o["other_parts_vertical_force_max_N"] or 0.0))
    P("  Rail force in the last 2 s: mean %.1f N, largest %.1f N; largest of the run %.1f N. Roll torque up to %.2f N m, yaw torque up to %.2f N m." % (
        o["rail_lateral_force_last_2s_N"][0], o["rail_lateral_force_last_2s_N"][1], o["rail_lateral_force_max_N"], o["rail_roll_torque_max_Nm"], o["rail_yaw_torque_max_Nm"]))
    P("  Joint readings at the end (degrees): " + ", ".join("%s %+.1f" % (k, v) for k, v in o["joint_readings_end_deg"].items()))
    P("  Joints that reached a limit during the run: %s" % (", ".join(o["joints_that_reached_a_limit_deg"]) or "none"))
    P("  Lowest sole clearance %.4f m." % o["lowest_sole_clearance_m"])
json.dump({"model": os.path.join(HERE, "w2l_li.xml"), "static_run": STATIC, "runs": allout}, open(os.path.join(OUT, "stand_summary.json"), "w", encoding="utf-8"), indent=1)
open(os.path.join(OUT, "stand_report.txt"), "w", encoding="utf-8").write("\n".join(say) + "\n")
print("\nwrote", os.path.join(OUT, "stand_report.txt"))
