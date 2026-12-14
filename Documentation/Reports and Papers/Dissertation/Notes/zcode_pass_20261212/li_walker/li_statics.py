"""Static analysis of Li's walker: standing torque, muscle capacity, and posture stability.

What this is. Kinematics and statics only, evaluated by mj_forward, mj_kinematics and mj_inverse at fixed postures.
There is no time stepping and no simulation. Three sources feed every number:
  1. The MuJoCo port of the body (w2l_ground.xml) for kinematics: masses, joint positions and limits, and muscle
     attachment sites. compare_aproj.py shows these equal Li's own project file
     (Neuromechanical_Models\\Li Model\\walk tester rearranged.aproj).
  2. Li's own muscle settings, read from his project file (aproj_compare.json).
  3. AnimatLab's muscle equation, from the public source (LinearHillMuscle.cpp, LengthTensionGain.cpp, SigmoidGain.cpp;
     copies in animatlab_source_reference\\):
        TL(L)   = max(0, 1 - ((L - L0)/Lwidth)^2)
        Act(Vm) = b / (1 + exp(c (a - Vm)))          in newtons; b is the sigmoid ceiling of each muscle
        dT/dt   = (Kse/B) (Kpe (L - L0) + B v - (1 + Kpe/Kse) T + TL(L) Act(Vm))
     Steady state at zero velocity: T = (Kse/(Kse+Kpe)) (Kpe (L - L0) + b TL(L)), clamped to [0, MaximumTension].

    D:\\Anaconda\\envs\\myo\\python.exe -I li_statics.py [output folder]
Outputs, in the output folder (default: a temp folder): results.json, tables\\*.csv, RESULTS.md. The large grids
(T3, T5, T6b) are regenerated on each run and are not kept in the repo.
Inputs next to this script: aproj_compare.json (written by compare_aproj.py).
"""
import csv
import json
import math
import os
import re
import sys
import tempfile
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

HERE = Path(__file__).resolve().parent
REPO = Path(os.environ.get("BIPEDAL_REPO", r"D:\GitHub\Bipedal_Robot"))
XML = REPO / "Code" / "MuJoCo_SNS" / "spinal" / "w2l_mujoco" / "w2l_ground.xml"
CMP = json.loads((HERE / "aproj_compare.json").read_text(encoding="utf-8"))
OUT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(tempfile.gettempdir()) / "li_statics_out"
OUT_TAB = OUT / "tables"
OUT_TAB.mkdir(parents=True, exist_ok=True)
G = 9.8
DEG = 180.0 / math.pi

# Evaluation model: ground plane moved away and all collisions switched off. Ground forces are imposed analytically in
# demand(); the port's overlapping thigh and shin boxes generate no forces here.
src = XML.read_text(encoding="utf-8")
GROUND = 'name="ground" type="plane" size="5 5 0.1" pos="0 0 0"'
assert src.count(GROUND) == 1
m = mujoco.MjModel.from_xml_string(src.replace(GROUND, GROUND.replace('pos="0 0 0"', 'pos="0 0 -10"')))
m.geom_contype[:] = 0
m.geom_conaffinity[:] = 0
# second copy for the independent check: joint limits switched off, so limit forces cannot enter the comparison
m_inv = mujoco.MjModel.from_xml_string(src.replace(GROUND, GROUND.replace('pos="0 0 0"', 'pos="0 0 -10"')))
m_inv.geom_contype[:] = 0
m_inv.geom_conaffinity[:] = 0
m_inv.jnt_limited[:] = 0


def jid(n):
    return mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)


def gid(n):
    return mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_GEOM, n)


JOINTS = ["hip_L", "knee_L", "ankle_L", "toe_L", "hip_R", "knee_R", "ankle_R", "toe_R"]
MAIN = ["hip_L", "knee_L", "ankle_L", "hip_R", "knee_R", "ankle_R"]
QADR = {j: m.jnt_qposadr[jid(j)] for j in JOINTS}
DADR = {j: m.jnt_dofadr[jid(j)] for j in JOINTS}
DADR_INV = {j: m_inv.jnt_dofadr[mujoco.mj_name2id(m_inv, mujoco.mjtObj.mjOBJ_JOINT, j)] for j in JOINTS}
JRANGE = {j: tuple(float(x) for x in np.degrees(m.jnt_range[jid(j)])) for j in JOINTS if m.jnt_limited[jid(j)]}
ROOT = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_BODY, "Root")
TOTAL_MASS = float(m.body_subtreemass[ROOT])
W = TOTAL_MASS * G
TID = m.actuator_trnid[:, 0]                      # 14 tendons in the model: 12 muscles and 2 toe springs

# ------------------------------------------------------------------ Li's muscles on the port's attachment sites
PORT2LI = {
    "hip_L_flx": "hip_L_swing", "hip_L_ext": "hip_L_stance", "hip_R_ext": "hip_R_swing", "hip_R_flx": "hip_R_stance",
    "knee_L_flx": "knee_L_swing", "knee_L_ext": "knee_L_stance", "knee_R_flx": "knee_R_swing", "knee_R_ext": "knee_R_stance",
    "ankle_L_flx": "ankle_L_swing", "ankle_L_ext": "ankle_L_stance", "ankle_R_flx": "ankle_R_swing",
    "ankle_R_ext": "ankle_R_stance"}
TENDONS = dict(re.findall(r'<spatial name="([^"]+)">(.*?)</spatial>', src, flags=re.S))
SITES = {t: re.findall(r'<site site="([^"]+)"', body) for t, body in TENDONS.items()}
ACT_TENDON = dict(re.findall(r'<muscle name="([^"]+)" tendon="([^"]+)"', src))
MUS = []
for pname, lname in PORT2LI.items():
    p = CMP["li"]["muscles"][lname]
    got = sorted(s.replace("site_", "").replace("-", "_").lower() for s in SITES[ACT_TENDON[pname]])
    want = sorted(a.replace("-", "_").lower() for a in p["attachments"])
    assert got == want, ("attachment mismatch", pname, lname, got, want)
    joint, side, group = lname.split("_")
    MUS.append(dict(port=pname, name=lname, side=side, joint=joint, group=group, attachments=p["attachments"],
                    L0=p["L0"], Lw=p["lwidth"], b_s=p["stimulus"]["b"], c_s=p["stimulus"]["c"], a_s=p["stimulus"]["a"],
                    kse=p["kse"], kpe=p["kpe"], bdamp=p["B"], max_tension=p["max_tension"],
                    tau_ms=1000.0 * p["B"] / (p["kse"] + p["kpe"])))
IDX = {mu["port"]: MUS.index(mu) for mu in MUS}
PMI = [IDX[m.actuator(i).name] for i in range(m.nu)]    # port actuator index -> row of MUS


def li_tension(mu, L, drive=1.0):
    """Steady tension of one of Li's muscles (newtons)."""
    tl = max(0.0, 1.0 - ((L - mu["L0"]) / mu["Lw"]) ** 2)
    f = mu["kse"] / (mu["kse"] + mu["kpe"])
    return min(mu["max_tension"], max(0.0, f * (mu["kpe"] * (L - mu["L0"]) + mu["b_s"] * tl * drive)))


# ------------------------------------------------------------------ pose helpers
IDQ = np.array([1.0, 0.0, 0.0, 0.0])
CORNER = np.array([(a, b, c) for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)], float)
SCR = mujoco.MjData(m)


def qy(a):
    return np.array([math.cos(a / 2), 0.0, math.sin(a / 2), 0.0])


def qx(a):
    return np.array([math.cos(a / 2), math.sin(a / 2), 0.0, 0.0])


def qmat(q):
    return np.array([[1 - 2 * (q[2] ** 2 + q[3] ** 2), 2 * (q[1] * q[2] - q[0] * q[3]), 2 * (q[1] * q[3] + q[0] * q[2])],
                     [2 * (q[1] * q[2] + q[0] * q[3]), 1 - 2 * (q[1] ** 2 + q[3] ** 2), 2 * (q[2] * q[3] - q[0] * q[1])],
                     [2 * (q[1] * q[3] - q[0] * q[2]), 2 * (q[2] * q[3] + q[0] * q[1]), 1 - 2 * (q[1] ** 2 + q[2] ** 2)]])


def qmul(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array([w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2, w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
                     w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2, w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2])


def set_pose(root_pos, root_quat, ang, fwd=True):
    d = mujoco.MjData(m)
    d.qpos[0:3] = root_pos
    d.qpos[3:7] = root_quat
    for k, v in ang.items():
        d.qpos[QADR[k]] = v
    (mujoco.mj_forward if fwd else mujoco.mj_kinematics)(m, d)
    return d


def lengths(qpos, ang):
    """Tendon lengths of the port's 12 muscles at a pose (kinematics only)."""
    SCR.qpos[:] = qpos
    for k, v in ang.items():
        SCR.qpos[QADR[k]] = v
    mujoco.mj_kinematics(m, SCR)
    mujoco.mj_tendon(m, SCR)
    return SCR.ten_length[TID].copy()


def corners(d, g):
    R = d.geom_xmat[g].reshape(3, 3)
    return d.geom_xpos[g] + (CORNER * m.geom_size[g]) @ R.T


def pitch_of(d, g):
    """Pitch of the fore-aft axis of a box in the sagittal plane (rad). Positive: front end up."""
    ex = d.geom_xmat[g].reshape(3, 3)[:, 0]
    return math.atan2(ex[2], abs(ex[0]) + 1e-300) if ex[0] > 0 else math.atan2(-ex[2], -ex[0])


def level_pose(ang, side="L"):
    """Move the model rigidly so that the foot box of `side` is level, its lowest corner at z = 0, its ankle at x = 0."""
    d0 = set_pose(np.zeros(3), IDQ, ang)
    R = d0.geom_xmat[gid("foot_%s" % side)].reshape(3, 3)
    n = R[:, 2] * (1.0 if R[2, 2] < 0 else -1.0)          # downward normal of the bottom face
    a = math.atan2(n[0], -n[2])                           # rotation about +y that levels it
    c, s = math.cos(a), math.sin(a)
    Rm = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    cz = (corners(d0, gid("foot_%s" % side)) @ Rm.T)[:, 2].min()
    p = Rm @ d0.xanchor[jid("ankle_%s" % side)]
    return set_pose(np.array([-p[0], 0.0, -cz]), qy(a), ang)


def anat(d, side="L"):
    """Sagittal angles in degrees from joint positions and the sole direction.
    trunk_pitch: top forward positive. hip_flex: knee forward of the trunk's down axis.
    knee_flex: ankle behind the thigh line. ankle_dorsi: toe up from the perpendicular of the shank line."""
    hip, knee, ank = (d.xanchor[jid(n + "_" + side)] for n in ("hip", "knee", "ankle"))

    def phi(v):
        return math.atan2(v[0], -v[2])

    R = d.xmat[ROOT].reshape(3, 3)
    thigh, shank = knee - hip, ank - knee
    Rf = d.geom_xmat[gid("foot_%s" % side)].reshape(3, 3)
    fwd = Rf[:, 0] * (1.0 if Rf[0, 0] > 0 else -1.0)
    return {"trunk_pitch": math.atan2(R[0, 2], R[2, 2]) * DEG,
            "hip_flex": (phi(thigh) - phi(-R[:, 2])) * DEG, "knee_flex": (phi(thigh) - phi(shank)) * DEG,
            "ankle_dorsi": ((math.pi / 2 - phi(shank)) - math.atan2(fwd[0], fwd[2])) * DEG}


SPAWN = {"hip_L": 0.0, "hip_R": 0.0, "knee_L": 0.0, "knee_R": 0.0, "ankle_L": -0.21816616, "ankle_R": -0.21816616,
         "toe_L": 0.0, "toe_R": 0.0}

# toe angles that line each toe box up with its foot box (the sole continues straight through the toe joint)
TOE = {}
for _s in ("L", "R"):
    _f = lambda t, _s=_s: pitch_of(level_pose({**SPAWN, "toe_%s" % _s: t}, _s), gid("toe_%s" % _s)) - \
        pitch_of(level_pose({**SPAWN, "toe_%s" % _s: t}, _s), gid("foot_%s" % _s))
    a0, a1, f0, f1 = 0.0, 0.05, _f(0.0), _f(0.05)
    for _ in range(60):
        a2 = a1 - f1 * (a1 - a0) / (f1 - f0)
        a0, f0, a1, f1 = a1, f1, a2, _f(a2)
        if abs(f1) < 1e-12:
            break
    assert abs(f1) < 1e-9, ("toe alignment failed", _s, f1)
    TOE["toe_%s" % _s] = a1


def sym(qh, qk, qa):
    return {"hip_L": qh, "hip_R": qh, "knee_L": qk, "knee_R": qk, "ankle_L": qa, "ankle_R": qa, **TOE}


def support(d, side="L"):
    """Sole extents (m) from the heel pad, foot box, toe box and toe pad of one foot."""
    pts = np.vstack([corners(d, gid(n)) for n in ("foot_%s_contact" % side, "foot_%s" % side, "toe_%s" % side,
                                                  "toe_%s_contact" % side)])
    pads = np.vstack([corners(d, gid("foot_%s_contact" % side)), corners(d, gid("toe_%s_contact" % side))])
    return {"x_rear": float(pts[:, 0].min()), "x_front": float(pts[:, 0].max()),
            "y_min": float(pads[:, 1].min()), "y_max": float(pads[:, 1].max())}


D_SPAWN_LEVEL = level_pose({**SPAWN, **TOE})
SUP = support(D_SPAWN_LEVEL)                    # fixed for a level foot whose ankle sits at x = 0
X_MID = 0.5 * (SUP["x_rear"] + SUP["x_front"])


def deriv(key, joint, h=1e-4, level=True):
    a1 = dict(SPAWN)
    a1[joint] += h
    a0 = dict(SPAWN)
    a0[joint] -= h
    f = (lambda a: anat(level_pose({**a, **TOE}))[key]) if level else (lambda a: anat(set_pose(np.zeros(3), IDQ, a))[key])
    return (f(a1) - f(a0)) / (2 * h) * math.pi / 180.0      # degrees per degree


SGN = {"hip": deriv("hip_flex", "hip_L", level=False), "knee": deriv("knee_flex", "knee_L", level=False),
       "ankle": deriv("ankle_dorsi", "ankle_L", level=False), "trunk_hip": deriv("trunk_pitch", "hip_L"),
       "trunk_ankle": deriv("trunk_pitch", "ankle_L")}
SH, SK = (1.0 if SGN["hip"] > 0 else -1.0), (1.0 if SGN["knee"] > 0 else -1.0)


def hip_for(qk, qa, psi_deg, qh_guess=None, other=None):
    """Hip angle that gives trunk pitch psi with the knee, ankle and foot fixed. Returns (angle, data)."""
    def pitch(qh):
        ang = sym(qh, qk, qa)
        if other:
            ang.update(other)
        d = level_pose(ang)
        return anat(d)["trunk_pitch"], d

    if qh_guess is None:
        qh = 0.0
    else:
        qh = qh_guess
    p, d = pitch(qh)
    if qh_guess is None:                       # first guess from the measured slope (trunk pitch is linear in the hip angle)
        qh = qh + (psi_deg - p) / SGN["trunk_hip"] / DEG
        p, d = pitch(qh)
    for _ in range(12):
        if abs(p - psi_deg) < 1e-9:
            break
        qh2 = qh + 1e-4
        p2 = anat(level_pose({**sym(qh2, qk, qa), **(other or {})}))["trunk_pitch"]
        qh = qh + (psi_deg - p) * 1e-4 / (p2 - p)
        p, d = pitch(qh)
    return qh, d, abs(p - psi_deg) < 1e-7


def q_of(joint, deg):
    """Model angle change that adds `deg` of anatomic flexion (hip, knee) or dorsiflexion (ankle)."""
    return deg / DEG / SGN[joint]


PORT_OF = {MUS[PMI[i]]["name"]: i for i in range(m.nu)}


# ------------------------------------------------------------------ muscles and statics
JCOL = {j: i for i, j in enumerate(MAIN)}


def arms(d):
    """r[i, j]: torque on joint j per newton of tension in port actuator i (engine sign), central differences."""
    R = np.zeros((m.nu, len(MAIN)))
    h = 1e-6
    for j in MAIN:
        a1 = {k: d.qpos[QADR[k]] for k in JOINTS}
        a0 = dict(a1)
        a1[j] += h
        a0[j] -= h
        R[:, JCOL[j]] = -(lengths(d.qpos, a1) - lengths(d.qpos, a0)) / (2 * h)
    return R


def port_forces(d):
    """Force the port's own muscles compute at full activation, engine units."""
    out = np.zeros(m.nu)
    for i in range(m.nu):
        d2 = mujoco.MjData(m)
        d2.qpos[:] = d.qpos
        d2.act[i] = m.actuator_gainprm[i, 1]
        d2.ctrl[i] = m.actuator_gainprm[i, 1]
        mujoco.mj_forward(m, d2)
        out[i] = d2.actuator_force[i]
    return out


def muscles_at(d, port=False):
    L = d.ten_length[TID].copy()
    R = arms(d)
    T = np.array([li_tension(MUS[PMI[i]], L[i]) for i in range(m.nu)])
    tau = R * T[:, None]
    out = {"L": L, "R": R, "T": T, "cap_pos": tau.clip(min=0).sum(0), "cap_neg": -tau.clip(max=0).sum(0)}
    if port:
        out["Tport"] = port_forces(d)
    return out


def demand(d, stance, cop=None):
    """Generalized torque each joint must supply (model sign) in static equilibrium.
    stance: vertical ground force (N) per side. cop: x of the point where each foot presses (default: under the center
    of mass)."""
    com = d.subtree_com[ROOT]
    out = {}
    for side in ("L", "R"):
        F = stance.get(side, 0.0)
        xc = com[0] if cop is None or side not in cop else cop[side]
        for jn in ("hip", "knee", "ankle"):
            j = jid("%s_%s" % (jn, side))
            b = m.jnt_bodyid[j]
            p = d.xanchor[j]
            r1 = d.subtree_com[b] - p
            r2 = np.array([xc, com[1], 0.0]) - p
            ext = d.xaxis[j] @ (np.cross(r1, np.array([0, 0, -G * m.body_subtreemass[b]])) + np.cross(r2, np.array([0, 0, F])))
            out["%s_%s" % (jn, side)] = -float(ext)
    return out


def demand_by_inverse(d, stance, cop=None):
    """The same torques from MuJoCo inverse dynamics plus the engine's own force application (independent check)."""
    d2 = mujoco.MjData(m_inv)
    d2.qpos[:] = d.qpos
    mujoco.mj_inverse(m_inv, d2)
    fr = np.zeros(m_inv.nv)
    com = d.subtree_com[ROOT]
    for side, F in stance.items():
        xc = com[0] if cop is None or side not in cop else cop[side]
        mujoco.mj_applyFT(m_inv, d2, np.array([0.0, 0.0, F]), np.zeros(3), np.array([xc, com[1], 0.0]),
                          mujoco.mj_name2id(m_inv, mujoco.mjtObj.mjOBJ_BODY, "foot_%s" % side), fr)
    return {j: float(d2.qfrc_inverse[DADR_INV[j]] - fr[DADR_INV[j]]) for j in MAIN}


def named(dem, cap):
    """Model-sign torques put into anatomic directions."""
    out = {}
    for jn, sg in (("hip", SH), ("knee", SK), ("ankle", 1.0 if SGN["ankle"] > 0 else -1.0)):
        for side in "LR":
            c = JCOL["%s_%s" % (jn, side)]
            t = dem["%s_%s" % (jn, side)]
            cap_flex = cap["cap_pos"][c] if sg > 0 else cap["cap_neg"][c]
            cap_ext = cap["cap_neg"][c] if sg > 0 else cap["cap_pos"][c]
            need_flex = t * sg > 0
            wa, wb = ("flexion", "extension") if jn != "ankle" else ("dorsiflexion", "plantarflexion")
            out["%s_%s" % (jn, side)] = {"need_dir": (wa if need_flex else (wb if t * sg < 0 else "none")),
                                         "need": abs(t), "cap": cap_flex if need_flex else cap_ext,
                                         "cap_a": float(cap_flex), "cap_b": float(cap_ext),
                                         "cap_a_word": wa, "cap_b_word": wb, "model_tau": t}
    return out


def report(d, stance):
    cap = muscles_at(d)
    dem = demand(d, stance)
    inv = demand_by_inverse(d, stance)
    nt = named(dem, cap)
    inv_diff = max(abs(dem[j] - inv[j]) for j in MAIN)
    return {"named": nt, "cap": cap, "dem": dem, "inverse_check": inv_diff,
            "min_ratio": min((v["cap"] / v["need"] if v["need"] > 1e-9 else float("inf")) for v in nt.values()),
            "all_within": all(v["need"] <= v["cap"] + 1e-9 for v in nt.values())}


def in_range(d, joints):
    return all(JRANGE[j][0] - 1e-9 <= math.degrees(d.qpos[QADR[j]]) <= JRANGE[j][1] + 1e-9 for j in joints)


def inside_limits(d, margin_deg=1.0):
    return all(JRANGE[j][0] + margin_deg <= math.degrees(d.qpos[QADR[j]]) <= JRANGE[j][1] - margin_deg
               for j in ("hip_L", "hip_R", "knee_L", "knee_R", "ankle_L", "ankle_R"))


def table(name, rows):
    keys = []
    for r in rows:
        for k, v in r.items():
            if not isinstance(v, (dict, list)) and k not in keys:
                keys.append(k)
    with open(OUT_TAB / ("%s.csv" % name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(keys)
        for r in rows:
            w.writerow([r.get(k) for k in keys])


# ================================================================== sections
def body_facts():
    d = D_SPAWN_LEVEL
    hip, knee, ank = (d.xanchor[jid(n + "_L")] for n in ("hip", "knee", "ankle"))
    hips = [d.xanchor[jid("hip_%s" % s)] for s in "LR"]
    anks = [d.xanchor[jid("ankle_%s" % s)] for s in "LR"]
    return {
        "total_mass_kg": TOTAL_MASS, "weight_N": W, "trunk_mass_kg": float(m.body_mass[ROOT]),
        "one_leg_mass_kg": float(m.body_subtreemass[m.body("femur_L").id]),
        "hip_to_knee_m": float(np.linalg.norm(knee - hip)), "knee_to_ankle_m": float(np.linalg.norm(ank - knee)),
        "ankle_axis_height_m": float(ank[2]),
        "support_rear_of_ankle_m": SUP["x_rear"], "support_front_of_ankle_m": SUP["x_front"],
        "support_length_m": SUP["x_front"] - SUP["x_rear"], "support_mid_of_ankle_m": X_MID,
        "foot_width_m": SUP["y_max"] - SUP["y_min"], "left_foot_y_m": [SUP["y_min"], SUP["y_max"]],
        "right_foot_y_m": [support(d, "R")["y_min"], support(d, "R")["y_max"]],
        "hip_lateral_m": [float(hips[0][1]), float(hips[1][1])], "ankle_lateral_m": [float(anks[0][1]), float(anks[1][1])],
        "joint_ranges_deg": JRANGE, "sign_conventions_deg_per_deg": {k: float(v) for k, v in SGN.items()},
        "toe_alignment_angle_deg": {k: math.degrees(v) for k, v in TOE.items()},
        "trunk_com_offset_from_root_m": [float(x) for x in m.body_ipos[ROOT]],
        "spawn_attitude_level": {"com_ahead_of_ankle_m": float(d.subtree_com[ROOT][0]), "anat": anat(d)},
        # hip motion in measured degrees: which end of the reading range is flexion follows the measured sign SGN["hip"]
        "hip_flexion_allowed_deg": anat(d)["hip_flex"] + max(SGN["hip"] * JRANGE["hip_L"][0], SGN["hip"] * JRANGE["hip_L"][1]),
        "hip_extension_allowed_deg": -(anat(d)["hip_flex"] + min(SGN["hip"] * JRANGE["hip_L"][0], SGN["hip"] * JRANGE["hip_L"][1])),
        "largest_offplane_joint_axis_part": float(max(math.hypot(d.xaxis[jid(j)][0], d.xaxis[jid(j)][2]) for j in JOINTS)),
    }


def replay_facts():
    """Travel, speed and trunk height from Li's archived AnimatLab replay."""
    path = Path(r"D:\GitHub\Bipedal_Robot\Neuromechanical_Models\Li Model\DataTool_7.txt")
    a = np.loadtxt(path, skiprows=1)
    t, dist, hgt = a[:, 1], a[:, 9], a[:, 8]
    i = int(np.argmax(dist))
    sel = (t >= 2.0) & (t < 8.0)
    return {"file": str(path), "travel_m": float(dist[i] - dist[0]), "duration_s": float(t[i]),
            "mean_speed_mps": float((dist[i] - dist[0]) / t[i]), "speed_2_to_8_mps": float(np.polyfit(t[sel], dist[sel], 1)[0]),
            "height_min_m_2_to_8": float(hgt[sel].min()), "height_max_m_2_to_8": float(hgt[sel].max()),
            "height_min_m": float(hgt[sel].min()), "height_max_m": float(hgt[sel].max())}


def sym_grid():
    """All symmetric two-foot postures with level feet inside the ankle and knee ranges, trunk pitch -10 to 10 deg."""
    rows = []
    kr = JRANGE["knee_L"]
    ar = JRANGE["ankle_L"]
    for kappa in np.arange(0.0, -kr[0] + 1e-9, 2.5):
        qk = q_of("knee", kappa)
        for qad in np.arange(ar[0], ar[1] + 1e-9, 0.5):
            qa = qad / DEG
            qh_g = None
            for psi in np.arange(-60.0, 12.51, 2.5):
                qh, d, ok = hip_for(qk, qa, psi, qh_g)
                qh_g = qh
                a = anat(d)
                cx = float(d.subtree_com[ROOT][0])
                dbl = report(d, {"L": W / 2, "R": W / 2})
                sgl = report(d, {"L": W})
                hipok = in_range(d, ["hip_L", "hip_R"])
                rows.append({
                    "knee_flex_deg": float(kappa), "ankle_dorsi_deg": a["ankle_dorsi"], "q_ankle_deg": qad,
                    "trunk_pitch_deg": a["trunk_pitch"], "hip_flex_deg": a["hip_flex"], "q_hip_deg": math.degrees(qh),
                    "hip_in_range": hipok, "hip_converged": bool(ok), "inside_limits_1deg": inside_limits(d),
                    "com_ahead_of_ankle_m": cx, "rear_margin_m": cx - SUP["x_rear"], "front_margin_m": SUP["x_front"] - cx,
                    "com_over_support": bool(SUP["x_rear"] <= cx <= SUP["x_front"]),
                    "com_height_m": float(d.subtree_com[ROOT][2]), "hip_height_m": float(d.xanchor[jid("hip_L")][2]),
                    "right_sole_offset_m": float(corners(d, gid("foot_R"))[:, 2].min()),
                    "dbl_all_within": dbl["all_within"], "dbl_min_ratio": dbl["min_ratio"],
                    "dbl_hip_need_Nm": dbl["named"]["hip_L"]["need"], "dbl_hip_cap_Nm": dbl["named"]["hip_L"]["cap"],
                    "dbl_knee_need_Nm": dbl["named"]["knee_L"]["need"], "dbl_knee_cap_Nm": dbl["named"]["knee_L"]["cap"],
                    "dbl_ankle_need_Nm": dbl["named"]["ankle_L"]["need"], "dbl_ankle_cap_Nm": dbl["named"]["ankle_L"]["cap"],
                    "dbl_ankle_dir": dbl["named"]["ankle_L"]["need_dir"],
                    "hip_cap_flexion_Nm": dbl["named"]["hip_L"]["cap_a"], "hip_cap_extension_Nm": dbl["named"]["hip_L"]["cap_b"],
                    "hip_stance_length_m": float(d.ten_length[TID[PORT_OF["hip_L_stance"]]]),
                    "sgl_all_within": sgl["all_within"], "sgl_min_ratio": sgl["min_ratio"],
                    "sgl_hip_need_Nm": sgl["named"]["hip_L"]["need"], "sgl_hip_cap_Nm": sgl["named"]["hip_L"]["cap"],
                    "sgl_knee_need_Nm": sgl["named"]["knee_L"]["need"], "sgl_knee_cap_Nm": sgl["named"]["knee_L"]["cap"],
                    "sgl_ankle_need_Nm": sgl["named"]["ankle_L"]["need"], "sgl_ankle_cap_Nm": sgl["named"]["ankle_L"]["cap"],
                    "inverse_check_Nm": max(dbl["inverse_check"], sgl["inverse_check"]),
                    "qk_rad": qk, "qa_rad": qa, "qh_rad": qh, "_d": d,
                })
    return rows


DIRNAME = {"pos": "positive model direction", "neg": "negative model direction"}


def muscles_table(d):
    mu = muscles_at(d, port=True)
    rows = []
    for i in range(m.nu):
        M = MUS[PMI[i]]
        key = "%s_%s" % (M["joint"], M["side"])
        L = float(mu["L"][i])
        tl = max(0.0, 1.0 - ((L - M["L0"]) / M["Lw"]) ** 2)
        f = M["kse"] / (M["kse"] + M["kpe"])
        arm = float(mu["R"][i, JCOL[key]])
        # direction of the torque this muscle produces about its joint, in anatomic words
        sg = {"hip": SH, "knee": SK, "ankle": (1.0 if SGN["ankle"] > 0 else -1.0)}[M["joint"]]
        eff = arm * sg
        word = {"hip": "flexion" if eff > 0 else "extension", "knee": "flexion" if eff > 0 else "extension",
                "ankle": "dorsiflexion" if eff > 0 else "plantarflexion"}[M["joint"]]
        rows.append({
            "muscle": M["name"], "side": M["side"], "joint": M["joint"], "pulls_toward": word,
            "attachments": " to ".join(M["attachments"]), "L0_m": M["L0"], "Lwidth_m": M["Lw"],
            "sigmoid_ceiling_N": M["b_s"], "Kse_N_per_m": M["kse"], "Kpe_N_per_m": M["kpe"],
            "clamp_N": M["max_tension"], "peak_active_at_L0_N": f * M["b_s"],
            "tension_time_constant_ms": M["tau_ms"], "length_at_standing_m": L, "TL_at_standing": tl,
            "passive_at_standing_N": min(M["max_tension"], max(0.0, f * M["kpe"] * (L - M["L0"]))),
            "tension_full_drive_N": float(mu["T"][i]), "moment_arm_m": arm,
            "torque_full_drive_Nm": arm * float(mu["T"][i]),
            "port_force_full_activation_N": float(mu["Tport"][i]), "clamp_times_TL_N": M["max_tension"] * tl,
        })
    table("T1_muscles", rows)
    return rows


def lean_scan(ref):
    """Rigid lean of the body above the ankles: the ankle angle runs over its whole range, hip and knee fixed."""
    q = {j: ref["_d"].qpos[QADR[j]] for j in JOINTS}
    rows = []
    ar = JRANGE["ankle_L"]
    for qad in np.arange(ar[0], ar[1] + 1e-9, 0.1):
        d = level_pose(sym(q["hip_L"], q["knee_L"], qad / DEG))
        a = anat(d)
        cx = float(d.subtree_com[ROOT][0])
        dbl = report(d, {"L": W / 2, "R": W / 2})
        sgl = report(d, {"L": W})
        rows.append({"q_ankle_deg": float(qad), "trunk_pitch_deg": a["trunk_pitch"], "ankle_dorsi_deg": a["ankle_dorsi"],
                     "com_ahead_of_ankle_m": cx, "rear_margin_m": cx - SUP["x_rear"], "front_margin_m": SUP["x_front"] - cx,
                     "com_over_support": bool(SUP["x_rear"] <= cx <= SUP["x_front"]),
                     "dbl_all_within": dbl["all_within"], "sgl_all_within": sgl["all_within"],
                     "dbl_ankle_need_Nm": dbl["named"]["ankle_L"]["need"], "dbl_ankle_cap_Nm": dbl["named"]["ankle_L"]["cap"],
                     "dbl_ankle_dir": dbl["named"]["ankle_L"]["need_dir"],
                     "sgl_ankle_need_Nm": sgl["named"]["ankle_L"]["need"], "sgl_ankle_cap_Nm": sgl["named"]["ankle_L"]["cap"],
                     "dbl_hip_need_Nm": dbl["named"]["hip_L"]["need"], "dbl_hip_cap_Nm": dbl["named"]["hip_L"]["cap"],
                     "dbl_knee_need_Nm": dbl["named"]["knee_L"]["need"], "dbl_knee_cap_Nm": dbl["named"]["knee_L"]["cap"],
                     "hip_cap_flexion_Nm": dbl["named"]["hip_L"]["cap_a"], "hip_cap_extension_Nm": dbl["named"]["hip_L"]["cap_b"],
                     "knee_cap_flexion_Nm": dbl["named"]["knee_L"]["cap_a"], "knee_cap_extension_Nm": dbl["named"]["knee_L"]["cap_b"],
                     "ankle_cap_dorsiflexion_Nm": dbl["named"]["ankle_L"]["cap_a"], "ankle_cap_plantarflexion_Nm": dbl["named"]["ankle_L"]["cap_b"],
                     "hip_stance_muscle_length_m": float(d.ten_length[TID[PORT_OF["hip_L_stance"]]]),
                     "hip_swing_muscle_length_m": float(d.ten_length[TID[PORT_OF["hip_L_swing"]]]),
                     "hip_height_m": float(d.xanchor[jid("hip_L")][2])})
    table("T4_lean", rows)
    q0 = math.degrees(q["ankle_L"])
    start = min(rows, key=lambda r: abs(r["q_ankle_deg"] - q0))
    out = {"start": start}
    sf = 1.0 if SGN["trunk_ankle"] > 0 else -1.0          # sign of the ankle change that pitches the trunk forward
    for direction, sgn in (("forward", sf), ("backward", -sf)):
        seq = sorted([r for r in rows if (r["q_ankle_deg"] - q0) * sgn >= -0.05], key=lambda r: (r["q_ankle_deg"] - q0) * sgn)
        lim = {}
        for key in ("com_over_support", "dbl_all_within", "sgl_all_within"):
            if not start[key]:
                lim[key] = "fails at the reference posture"
                continue
            bad = next((r for r in seq[1:] if not r[key]), None)
            lim[key] = None if bad is None else bad["q_ankle_deg"]
        lim["ankle_joint_limit"] = ar[1] if sgn > 0 else ar[0]
        fails = [v for v in lim.values() if isinstance(v, float)]
        first = min(fails, key=lambda v: abs(v - q0)) if fails else None
        reach = lim["ankle_joint_limit"] if first is None or abs(first - q0) > abs(lim["ankle_joint_limit"] - q0) else first
        ok = [r for r in seq if abs(r["q_ankle_deg"] - q0) <= abs(reach - q0) + 1e-9]
        out[direction] = {"limit_ankle_deg": {k: v for k, v in lim.items()},
                          "binding": [] if first is None else [k for k, v in lim.items()
                                                                 if isinstance(v, float) and abs(v - first) < 1e-9],
                          "stopped_by_ankle_joint_limit": abs(reach - lim["ankle_joint_limit"]) < 1e-9,
                          "ankle_travel_deg": abs(reach - q0),
                          "trunk_pitch_reached_deg": ok[-1]["trunk_pitch_deg"],
                          "com_ahead_of_ankle_reached_m": ok[-1]["com_ahead_of_ankle_m"],
                          "front_margin_reached_m": ok[-1]["front_margin_m"], "rear_margin_reached_m": ok[-1]["rear_margin_m"]}
        slack = next((r for r in seq[1:] if r["hip_cap_extension_Nm"] < 0.5), None)
        out[direction]["hip_extensor_slack_after_deg"] = None if slack is None else abs(slack["q_ankle_deg"] - q0)
        weak = next((r for r in seq[1:] if r["hip_cap_flexion_Nm"] < 0.5), None)
        out[direction]["hip_flexor_slack_after_deg"] = None if weak is None else abs(weak["q_ankle_deg"] - q0)
    out["com_travel_cm_per_deg"] = (abs(rows[-1]["com_ahead_of_ankle_m"] - rows[0]["com_ahead_of_ankle_m"]) * 100
                                    / abs(rows[-1]["trunk_pitch_deg"] - rows[0]["trunk_pitch_deg"]))
    out["ankle_range_total_deg"] = {"trunk_pitch": [rows[0]["trunk_pitch_deg"], rows[-1]["trunk_pitch_deg"]],
                                    "com_ahead_of_ankle_m": [rows[0]["com_ahead_of_ankle_m"], rows[-1]["com_ahead_of_ankle_m"]],
                                    "hip_height_m": [min(r["hip_height_m"] for r in rows), max(r["hip_height_m"] for r in rows)]}
    return rows, out


def single_support(ref):
    """Left leg alone on the ground and level. Right leg lifted: hip flexed 8 deg and knee flexed 30 deg, absolute angles."""
    rows = []
    ar = JRANGE["ankle_L"]
    for kappa in (ref["knee_flex_deg"], ref["knee_flex_deg"] + 5.0, ref["knee_flex_deg"] + 10.0, ref["knee_flex_deg"] + 15.0):
        qk = q_of("knee", kappa)
        for qad in np.arange(ar[0], ar[1] + 1e-9, 0.5):
            qa = qad / DEG
            qh_g = None
            for psi in np.arange(-30.0, 12.51, 2.5):
                qh, _, ok = hip_for(qk, qa, psi, qh_g)
                qh_g = qh
                ang = {"hip_L": qh, "knee_L": qk, "ankle_L": qa, "hip_R": q_of("hip", 8.0), "knee_R": q_of("knee", 30.0),
                       "ankle_R": qa, **TOE}
                d = level_pose(ang)
                a = anat(d, "L")
                cx = float(d.subtree_com[ROOT][0])
                sgl = report(d, {"L": W})
                dh = float(d.xanchor[jid("hip_L")][0] - d.xanchor[jid("ankle_L")][0])
                leg = float(np.linalg.norm(d.xanchor[jid("ankle_L")] - d.xanchor[jid("hip_L")]))
                clear = float(corners(d, gid("foot_R"))[:, 2].min())
                stance_ok = in_range(d, ["hip_L", "knee_L", "ankle_L"])
                rows.append({
                    "stance_knee_flex_deg": kappa, "q_ankle_deg": qad, "trunk_pitch_deg": a["trunk_pitch"], "hip_flex_deg": a["hip_flex"],
                    "ankle_dorsi_deg": a["ankle_dorsi"], "stance_ranges_ok": stance_ok, "hip_converged": bool(ok),
                    "hip_ahead_of_ankle_m": dh, "leg_inclination_deg": math.degrees(math.asin(max(-1.0, min(1.0, dh / leg)))),
                    "swing_foot_clearance_m": clear, "com_over_support": bool(SUP["x_rear"] <= cx <= SUP["x_front"]),
                    "com_ahead_of_ankle_m": cx, "all_within": sgl["all_within"], "min_ratio": sgl["min_ratio"],
                    "hip_need_Nm": sgl["named"]["hip_L"]["need"], "hip_cap_Nm": sgl["named"]["hip_L"]["cap"],
                    "hip_dir": sgl["named"]["hip_L"]["need_dir"], "knee_need_Nm": sgl["named"]["knee_L"]["need"],
                    "knee_cap_Nm": sgl["named"]["knee_L"]["cap"], "knee_dir": sgl["named"]["knee_L"]["need_dir"],
                    "ankle_need_Nm": sgl["named"]["ankle_L"]["need"], "ankle_cap_Nm": sgl["named"]["ankle_L"]["cap"],
                    "ankle_dir": sgl["named"]["ankle_L"]["need_dir"], "inverse_check_Nm": sgl["inverse_check"],
                    "admissible": bool(ok and stance_ok and clear > 0.005 and SUP["x_rear"] <= cx <= SUP["x_front"]
                                       and sgl["all_within"]),
                })
    table("T5_single_support", rows)
    return rows


def sharings(cx, sL, sR):
    """Load sharings between two feet that balance a body whose center of mass is at x = cx.
    Each foot's pressing point is sampled at five points of its sole; the load split follows from moment balance.
    Returns (force on the left foot, its pressing x, force on the right foot, its pressing x)."""
    out = []
    for u in np.linspace(0.0, 1.0, 5):
        for v in np.linspace(0.0, 1.0, 5):
            xL = sL["x_rear"] + u * (sL["x_front"] - sL["x_rear"])
            xR = sR["x_rear"] + v * (sR["x_front"] - sR["x_rear"])
            if abs(xL - xR) < 1e-9:
                if abs(xL - cx) < 1e-9:
                    out += [(W, xL, 0.0, xR), (W / 2, xL, W / 2, xR), (0.0, xL, W, xR)]
                continue
            FL = W * (cx - xR) / (xL - xR)
            if -1e-9 <= FL <= W + 1e-9:
                FL = float(min(max(FL, 0.0), W))
                out.append((FL, xL, W - FL, xR))
    return out


def feet_apart(ref):
    """Two level feet a distance s apart along the line of walking (left foot behind, right foot ahead), every joint
    inside its range. The rear leg is set by a grid over the trunk pitch and its knee and ankle angles (its hip angle
    gives the trunk pitch, its foot lies flat). The front leg's hip, knee and ankle angles are then solved so that its
    foot is level, on the ground, with its ankle s/2 ahead of the midpoint. Each posture is tested under the sampled
    sharings of the body's weight between the feet that keep each foot's pressing point inside its sole."""
    SIX = ("hip_L", "hip_R", "knee_L", "knee_R", "ankle_L", "ankle_R")
    STEPS = [0.0] + [float(x) for x in np.arange(0.05, 0.801, 0.05)]
    PITCH = [float(p) for p in np.arange(-30.0, 30.1, 5.0)]                  # trunk pitch, degrees (forward positive)
    KNEES = [float(k) for k in range(0, 61, 5)]                              # knee flexion from the straight setting, degrees
    ANKLES = [float(a) for a in np.arange(JRANGE["ankle_L"][0], JRANGE["ankle_L"][1] + 0.1, 2.5)]   # model angle, degrees
    ANG = ("trunk_pitch_deg", "rear_hip_flex_deg", "front_hip_flex_deg", "rear_knee_flex_deg", "front_knee_flex_deg",
           "rear_ankle_dorsi_deg", "front_ankle_dorsi_deg")
    RANGE_KEYS = (("rear_knee_flex_deg", "rear_knee"), ("front_knee_flex_deg", "front_knee"),
                  ("rear_hip_flex_deg", "rear_hip_flex"), ("front_hip_flex_deg", "front_hip_flex"),
                  ("trunk_pitch_deg", "trunk_pitch"))

    def newton(fun, x0, tol=1e-10, iters=60, step=0.05):
        x = np.array(x0, float)
        f = np.array(fun(x), float)
        for _ in range(iters):
            if np.max(np.abs(f)) < tol:
                return x, True
            Jm = np.zeros((f.size, x.size))
            for k in range(x.size):
                xp = x.copy()
                xp[k] += 1e-6
                Jm[:, k] = (np.array(fun(xp), float) - f) / 1e-6
            dx = np.linalg.lstsq(Jm, -f, rcond=None)[0]
            n = np.max(np.abs(dx))
            if n > step:
                dx *= step / n
            x = x + dx
            f = np.array(fun(x), float)
        return x, bool(np.max(np.abs(f)) < 1e-7)

    def posture(s, qh, qk, qa, y0):
        d0 = level_pose(sym(qh, qk, qa))
        tp = np.array([d0.qpos[0] - s / 2, d0.qpos[1], d0.qpos[2]])
        tq = d0.qpos[3:7]

        def fr(y):
            dd = set_pose(tp, tq, {"hip_L": qh, "knee_L": qk, "ankle_L": qa, "hip_R": y[0], "knee_R": y[1], "ankle_R": y[2], **TOE})
            # pitch_of returns radians; the other two residuals are lengths times ten. (Until the run on Li's body this read
            # "/ DEG", which shrank the pitch residual 3283 times and left the solver ill-conditioned.)
            return dd, [pitch_of(dd, gid("foot_R")) * DEG, (dd.xanchor[jid("ankle_R")][0] - s / 2) * 10,
                        corners(dd, gid("foot_R"))[:, 2].min() * 10]

        y, ok = newton(lambda z: fr(z)[1], y0)
        dd, res = fr(y)
        ok = bool(ok and np.max(np.abs(res)) < 1e-7)
        aL, aR = anat(dd, "L"), anat(dd, "R")
        ranges_ok = bool(ok and all(in_range(dd, [j]) for j in SIX))
        row = {"step_m": float(s), "converged": ok, "trunk_pitch_deg": aL["trunk_pitch"],
               "hip_height_m": float(dd.xanchor[jid("hip_L")][2]), "com_x_m": float(dd.subtree_com[ROOT][0]),
               "rear_hip_flex_deg": aL["hip_flex"], "front_hip_flex_deg": aR["hip_flex"],
               "rear_knee_flex_deg": aL["knee_flex"], "front_knee_flex_deg": aR["knee_flex"],
               "rear_ankle_dorsi_deg": aL["ankle_dorsi"], "front_ankle_dorsi_deg": aR["ankle_dorsi"],
               "ranges_ok": ranges_ok, "sharings_tested": 0, "balanceable": False, "holds_every": False, "holds_some": False,
               "ratio_all": 0.0, "ratio_any": 0.0}
        sh = sharings(row["com_x_m"], support(dd, "L"), support(dd, "R")) if ranges_ok else []
        row["sharings_tested"], row["balanceable"] = len(sh), bool(sh)
        if sh:
            cap = muscles_at(dd)
            ev = []
            for FL, xL, FR, xR in sh:
                nt = named(demand(dd, {"L": FL, "R": FR}, {"L": xL, "R": xR}), cap)
                ev.append({"ratio": min((v["cap"] / v["need"] if v["need"] > 1e-9 else float("inf")) for v in nt.values()),
                           "within": all(v["need"] <= v["cap"] + 1e-9 for v in nt.values()), "nt": nt, "share_L": FL / W})
            row["holds_every"] = bool(all(e["within"] for e in ev))
            row["holds_some"] = bool(any(e["within"] for e in ev))
            row["ratio_all"] = float(min(e["ratio"] for e in ev))
            row["ratio_any"] = float(max(e["ratio"] for e in ev))
            for tag, e in (("worst", min(ev, key=lambda e: e["ratio"])), ("best", max(ev, key=lambda e: e["ratio"]))):
                row["%s_load_on_rear_foot" % tag] = e["share_L"]
                for side, leg in (("L", "rear"), ("R", "front")):
                    for jn in ("hip", "knee", "ankle"):
                        v = e["nt"]["%s_%s" % (jn, side)]
                        row["%s_%s_%s_need_Nm" % (tag, leg, jn)] = v["need"]
                        row["%s_%s_%s_cap_Nm" % (tag, leg, jn)] = v["cap"]
                        row["%s_%s_%s_dir" % (tag, leg, jn)] = v["need_dir"]
        row["_y"] = y
        return row

    def summary(s, posts):
        conv = [p for p in posts if p["converged"]]
        rng = [p for p in conv if p["ranges_ok"]]
        bal = [p for p in rng if p["balanceable"]]
        ev = [p for p in bal if p["holds_every"]]
        so = [p for p in bal if p["holds_some"]]
        row = {"step_m": s, "postures_tried": len(posts), "front_leg_solved": len(conv), "joints_in_range": len(rng),
               "weight_over_soles": len(bal), "holds_every_n": len(ev), "holds_some_n": len(so)}
        for key, name in RANGE_KEYS:
            for pre, ps in (("some", so), ("every", ev)):
                row["%s_%s_min_deg" % (pre, name)] = min(p[key] for p in ps) if ps else None
                row["%s_%s_max_deg" % (pre, name)] = max(p[key] for p in ps) if ps else None
        for tag, ps, key, src in (("best_every", ev, "ratio_all", "worst"), ("best_some", so, "ratio_any", "best")):
            if ps:
                p = max(ps, key=lambda p: p[key])
                for k in ("ratio_all", "ratio_any", "hip_height_m", "com_x_m", "worst_load_on_rear_foot", "best_load_on_rear_foot") + ANG:
                    row["%s_%s" % (tag, k)] = p[k]
                for k in [k for k in p if k.startswith(src + "_")]:
                    row["%s_%s" % (tag, k[len(src) + 1:])] = p[k]
                for k in [k for k in p if k.startswith("worst_")]:      # least favorable sharing of the same posture
                    row["%s_%s" % (tag, k)] = p[k]
                tight = None
                for leg in ("rear", "front"):
                    for jn in ("hip", "knee", "ankle"):
                        need, cap = p["%s_%s_%s_need_Nm" % (src, leg, jn)], p["%s_%s_%s_cap_Nm" % (src, leg, jn)]
                        if need > 1e-9 and (tight is None or cap / need < tight[0]):
                            tight = (cap / need, leg, jn, need, cap, p["%s_%s_%s_dir" % (src, leg, jn)])
                if tight:
                    row["%s_tightest" % tag] = "%s %s" % (tight[1], tight[2])
                    row["%s_tightest_need_Nm" % tag], row["%s_tightest_cap_Nm" % tag] = tight[3], tight[4]
                    row["%s_tightest_dir" % tag] = tight[5]
        row["holds_every"], row["holds_some"] = bool(ev), bool(so)
        return row

    rows, grid, guess = [], [], {}
    for s in STEPS:
        posts = []
        for psi in PITCH:
            for kfl in KNEES:
                for aq in ANKLES:
                    qk, qa = q_of("knee", kfl), aq / DEG
                    qh, _, ok1 = hip_for(qk, qa, psi)
                    if not ok1 or not in_range(level_pose(sym(qh, qk, qa)), ["hip_L"]):
                        continue
                    p = posture(s, qh, qk, qa, guess.get((psi, kfl, aq), [qh, qk, qa]))
                    p["trunk_pitch_grid_deg"], p["rear_knee_grid_deg"], p["rear_ankle_grid_deg"] = psi, kfl, aq
                    y = p.pop("_y")
                    if p["converged"]:
                        guess[(psi, kfl, aq)] = y
                    posts.append(p)
        grid += posts
        rows.append(summary(s, posts))
    table("T6_feet_apart", rows)
    table("T6b_feet_apart_postures", grid)
    return rows


def at_limit(d, joints):
    """True when one of the joints sits within 0.01 degrees of a limit."""
    return any(min(abs(math.degrees(d.qpos[QADR[j]]) - JRANGE[j][0]), abs(math.degrees(d.qpos[QADR[j]]) - JRANGE[j][1])) < 0.01
               for j in joints)


def assignment_differences():
    """Li's muscle against the walker project's muscle on the same attachment path."""
    def key(p):
        return tuple(sorted(a.replace("-", "_").lower() for a in p["attachments"]))

    fields = (("ceiling", lambda q: q["stimulus"]["b"]), ("clamp", lambda q: q["max_tension"]), ("Kse", lambda q: q["kse"]),
              ("Kpe", lambda q: q["kpe"]), ("B", lambda q: q["B"]), ("rest length", lambda q: q["L0"]), ("width", lambda q: q["lwidth"]),
              ("sigmoid a", lambda q: q["stimulus"]["a"]), ("sigmoid c", lambda q: q["stimulus"]["c"]))
    w = {key(p): (n, p) for n, p in CMP["w2l"]["muscles"].items()}
    out = []
    for n, p in sorted(CMP["li"]["muscles"].items()):
        n2, p2 = w[key(p)]
        ch = ["%s %g to %g" % (nm, f(p), f(p2)) for nm, f in fields if abs(f(p) - f(p2)) > 1e-9 * max(1.0, abs(f(p)))]
        out.append({"attachments": " to ".join(p["attachments"]), "li_muscle": n, "walker_muscle": n2,
                    "li_ceiling_N": p["stimulus"]["b"], "li_clamp_N": p["max_tension"],
                    "walker_ceiling_N": p2["stimulus"]["b"], "walker_clamp_N": p2["max_tension"],
                    "changes": "; ".join(ch) if ch else "none", "name_kept": n == n2})
    return out


def walker_assignment_check(ref):
    """The reference posture with the muscle settings of the walker project the port was made from (same attachment paths)."""
    keys = ("L0", "Lw", "b_s", "c_s", "a_s", "kse", "kpe", "bdamp", "max_tension")
    keep = [{k: mu[k] for k in keys} for mu in MUS]
    try:
        for mu in MUS:
            q = CMP["w2l"]["muscles"][mu["port"]]
            mu.update(L0=q["L0"], Lw=q["lwidth"], b_s=q["stimulus"]["b"], c_s=q["stimulus"]["c"], a_s=q["stimulus"]["a"],
                      kse=q["kse"], kpe=q["kpe"], bdamp=q["B"], max_tension=q["max_tension"])
        dbl, sgl = report(ref["_d"], {"L": W / 2, "R": W / 2}), report(ref["_d"], {"L": W})
        out = {"double": dbl["named"], "single": sgl["named"], "all_within_double": dbl["all_within"],
               "min_ratio_double": dbl["min_ratio"], "all_within_single": sgl["all_within"], "min_ratio_single": sgl["min_ratio"]}
    finally:
        for mu, k in zip(MUS, keep):
            mu.update(k)
    mp = muscles_at(ref["_d"], port=True)                 # the port's own muscles, as the XML defines them
    tp = mp["R"] * mp["Tport"][:, None]                   # torque of each port muscle: moment arm times its own force
    cp, cn = tp.clip(min=0).sum(0), -tp.clip(max=0).sum(0)
    out["port"] = {jn: {"flexion": float(cp[c] if sg > 0 else cn[c]), "extension": float(cn[c] if sg > 0 else cp[c])}
                   for jn, sg in (("hip", SH), ("knee", SK), ("ankle", 1.0 if SGN["ankle"] > 0 else -1.0))
                   for c in [JCOL["%s_L" % jn]]}
    out["port_ankle_ratio"] = out["port"]["ankle"]["extension"] / report(ref["_d"], {"L": W / 2, "R": W / 2})["named"]["ankle_L"]["need"]
    out["port_over_li_per_path"] = {MUS[PMI[i]]["name"]: float(mp["Tport"][i] / mp["T"][i]) if mp["T"][i] > 1e-9 else None
                                    for i in range(m.nu)}
    return out


def swing_leg(ref):
    """Torque that holds the swinging right leg against gravity while the left leg carries the whole body."""
    rows = []
    for hf in (0.0, 7.0, 14.0):
        for kf in (2.0, 30.0, 58.0):
            ang = {j: ref["_d"].qpos[QADR[j]] for j in JOINTS}
            ang["hip_R"] = q_of("hip", hf)
            ang["knee_R"] = q_of("knee", kf)
            d = level_pose(ang)
            rp = report(d, {"L": W})
            aR = anat(d, "R")
            rows.append({"swing_hip_flex_deg": aR["hip_flex"], "swing_knee_flex_deg": aR["knee_flex"],
                         "hip_need_Nm": rp["named"]["hip_R"]["need"], "hip_cap_Nm": rp["named"]["hip_R"]["cap"],
                         "hip_dir": rp["named"]["hip_R"]["need_dir"], "knee_need_Nm": rp["named"]["knee_R"]["need"],
                         "knee_cap_Nm": rp["named"]["knee_R"]["cap"], "knee_dir": rp["named"]["knee_R"]["need_dir"],
                         "swing_within": all(v["need"] <= v["cap"] + 1e-9 for k, v in rp["named"].items() if k.endswith("_R")),
                         "swing_foot_min_z_m": float(corners(d, gid("foot_R"))[:, 2].min()),
                         "ranges_ok": in_range(d, ["hip_R", "knee_R"]), "at_limit": at_limit(d, ["hip_R", "knee_R"])})
    table("T7_swing_leg", rows)
    return rows


def qk_abs(kappa_deg):
    return q_of("knee", kappa_deg)


def lateral(ref):
    d = ref["_d"]
    com = d.subtree_com[ROOT]
    h = float(com[2])
    yL, yR = support(d, "L"), support(d, "R")
    out = {"com_height_m": h, "com_y_m": float(com[1]), "fall_time_constant_s": math.sqrt(h / G),
           "double_support_y_m": [min(yL["y_min"], yR["y_min"]), max(yL["y_max"], yR["y_max"])],
           "left_foot_y_m": [yL["y_min"], yL["y_max"]], "right_foot_y_m": [yR["y_min"], yR["y_max"]]}
    dy = out["double_support_y_m"]
    out["double_margin_m"] = [float(com[1] - dy[0]), float(dy[1] - com[1])]
    out["double_margin_deg"] = [math.degrees(math.atan(v / h)) for v in out["double_margin_m"]]
    out["single_left_margin_m"] = [float(com[1] - yL["y_min"]), float(yL["y_max"] - com[1])]
    out["single_left_margin_deg"] = [math.degrees(math.atan(v / h)) for v in out["single_left_margin_m"]]
    # rigid sideways tilt about the outer edge of the left foot: do any muscle lengths change?
    L0 = d.ten_length[TID].copy()
    th = 5.0 / DEG
    pivot = np.array([0.0, yL["y_min"], 0.0])
    Rm = qmat(qx(th))
    d2 = set_pose(pivot + Rm @ (d.qpos[0:3] - pivot), qmul(qx(th), d.qpos[3:7]), {j: d.qpos[QADR[j]] for j in JOINTS})
    out["tendon_change_under_rigid_sideways_tilt_5deg_m"] = float(np.max(np.abs(d2.ten_length[TID] - L0)))
    out["toe_dof_moment_under_tilt_Nm"] = 0.0
    edge = math.radians(min(abs(v) for v in out["double_margin_deg"]))
    out["time_for_an_unchecked_lean_to_reach_the_edge_s"] = {str(t0): math.sqrt(h / G) * math.acosh(edge / math.radians(t0))
                                                             for t0 in (0.5, 1.0, 2.0, 3.0) if edge > math.radians(t0)}
    return out


LI_RECORD_SOURCE = "Li's recorded walk, DataTool_7.txt, read by li_record_timing.py into tables/T9_li_record_timing.csv"


def li_record():
    """Li's recorded step timing from tables/T9_li_record_timing.csv, made by li_record_timing.py from his data file.
    A foot is on the ground while its foot or its toe channel reports contact. Stances and swings that begin after
    the first second are used; each swing runs from the lift-off of one stance to the touchdown of the next."""
    path = HERE / "tables" / "T9_li_record_timing.csv"
    if not os.path.exists(path):
        return None
    R = list(csv.DictReader(open(path, encoding="utf-8")))
    out = {"source": LI_RECORD_SOURCE}
    for side in ("L", "R"):
        rows = [r for r in R if r["foot"] == side]
        st, sw, per = [], [], []
        for r in rows:
            if float(r["touchdown_s"]) > 1.0 and r["swing_s"]:
                st.append(float(r["stance_s"]))
                sw.append(float(r["swing_s"]))
                per.append(float(r["step_period_s"]))
        out[side] = {"stance_s": [min(st), max(st)], "swing_s": [min(sw), max(sw)], "step_period_s": [min(per), max(per)], "swings": len(sw)}
    dbl = [float(r["stance_s"]) for r in R if r["foot"] == "both" and float(r["touchdown_s"]) > 1.0]
    out["double_support_s"] = [min(dbl), max(dbl)]
    return out


def lateral_timing(ref):
    """Rigid-body estimate of the sideways motion while one foot alone carries the body (nothing in the model acts
    sideways). The body tips about the inner edge of the stance foot; the weight starts at rest beside that edge.
    delta(t) = e (cosh(t / tau) - 1), tau = sqrt(h / g), e the starting distance from the edge, h the weight height."""
    d = ref["_d"]
    com = d.subtree_com[ROOT]
    h = float(com[2])
    tau = math.sqrt(h / G)
    yL, yR = support(d, "L"), support(d, "R")
    half = 0.5 * (yL["y_max"] - yL["y_min"])
    eL, eR = float(com[1]) - yL["y_max"], float(yR["y_min"] - com[1])     # weight to the inner edge of each foot
    width = 0.5 * ((yR["y_min"] + yR["y_max"]) - (yL["y_min"] + yL["y_max"]))

    def reach(e, delta):
        return tau * math.acosh(1.0 + delta / e)

    def travel(e, tt):
        return e * (math.cosh(tt / tau) - 1.0)

    def window(e):
        if e <= 1e-9:
            return None
        return {"inner_edge_s": reach(e, e), "middle_s": reach(e, e + half), "outer_edge_s": reach(e, e + 2 * half),
                "velocity_at_inner_edge_mps": e / tau * math.sinh(reach(e, e) / tau),
                "velocity_at_middle_mps": e / tau * math.sinh(reach(e, e + half) / tau),
                "velocity_at_outer_edge_mps": e / tau * math.sinh(reach(e, e + 2 * half) / tau)}

    out = {"weight_height_m": h, "time_constant_s": tau, "pad_width_m": 2 * half, "stance_width_m": width,
           "start_offset_m": [eL, eR], "left_stance": window(eL), "right_stance": window(eR)}
    rec = li_record()
    out["li_record"] = rec
    if rec:
        # left foot swings: the right foot carries the body (e = eR); right foot swings: the left foot carries it (e = eL)
        lo = min(rec["L"]["swing_s"][0], rec["R"]["swing_s"][0])
        hi = max(rec["L"]["swing_s"][1], rec["R"]["swing_s"][1])
        out["weight_travel_at_li_swing_m"] = {"swing_min_s": lo, "swing_max_s": hi,
                                               "right_foot_carries_m": [travel(eR, lo), travel(eR, hi)],
                                               "left_foot_carries_m": [travel(eL, lo), travel(eL, hi)]}
    out["stance_width_table"] = []
    for w in (0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.24, 0.28, 0.32):
        wn = window(w / 2 - half)
        out["stance_width_table"].append({"stance_width_m": w} if wn is None else dict({"stance_width_m": w}, **wn))
    table("T8_lateral_timing", out["stance_width_table"])
    return out


def li_default_pose():
    li = CMP["li"]
    tot = sum(b["mass_kg"] for b in li["boxes"].values())
    cx = cz = 0.0
    for name, b in li["boxes"].items():
        Rp = np.array(b["R_world"])
        c = np.array(b["pos_world_al"]) + (Rp @ np.array([0.02, 0.0, 0.0]) if name == "Root" else 0.0)
        cx += b["mass_kg"] * c[0]
        cz += b["mass_kg"] * c[1]
    cx, cz = cx / tot, cz / tot
    xs = []
    for name in ("foot_L_contact", "toe_L_contact", "foot_R_contact", "toe_R_contact"):
        b = li["boxes"][name]
        Rp = np.array(b["R_world"])
        L, Wd, H = b["lwh_al"]
        ext = (L / 2) * abs(Rp[0, 0]) + (H / 2) * abs(Rp[0, 1]) + (Wd / 2) * abs(Rp[0, 2])
        xs += [b["pos_world_al"][0] - ext, b["pos_world_al"][0] + ext]
    j = li["joints"]
    return {"mass_kg": tot, "com_x_al_m": cx, "com_height_al_m": cz, "support_x_al_m": [min(xs), max(xs)],
            "com_behind_heel_m": min(xs) - cx, "ankle_x_al_m": j["ankle_L"]["world_al"][0],
            "com_minus_ankle_m": cx - j["ankle_L"]["world_al"][0]}


def span(vals):
    return [float(min(vals)), float(max(vals))]


def write_md(R):
    """RESULTS.md, built from the computed values only."""
    b, ref, lat = R["body"], R["reference"], R["lateral"]
    L = R["lean"]
    f1 = lambda x: "%.1f" % x
    f2 = lambda x: "%.2f" % x
    f3 = lambda x: "%.3f" % x
    sp = lambda v, nd=1: ("%s to %s" % (("%." + str(nd) + "f") % v[0], ("%." + str(nd) + "f") % v[1])) if v else "none found"
    o = []
    A = o.append
    A("# Li's walker: standing torque, muscle capacity, and posture stability")
    A("")
    A("Static analysis. No simulation was run: nothing was stepped forward in time. Every value below is a kinematic or")
    A("static evaluation of the body at a fixed posture, produced by `li_statics.py` and written here by the same script.")
    A("")
    A("## 1. What was computed and what was not")
    A("")
    A("| Item | Status |")
    A("|---|---|")
    A("| Body facts of the model of this run (masses, boxes, joint positions and limits, attachments) | run |")
    A("| AnimatLab muscle equation read from the public source and evaluated with Li's settings | run (`probe_muscle_law.py`, `li_statics.py`) |")
    A("| Force that the MuJoCo port computes for the same muscles | run on a one-muscle test model (`probe_muscle_law.py`) |")
    A("| Standing postures with both feet flat: %d postures (knee and ankle readings and trunk pitch in fixed steps, see sym_grid) | run |" % R["grid_total"])
    A("| Feet apart with both feet flat: %d postures per separation, 17 separations | run (static) |" % R["T6"][0]["postures_tried"])
    A("| Joint torque needed against torque available, checked against MuJoCo inverse dynamics | run; largest difference %.1e N m over all postures |" % R["inverse_check_worst_Nm"])
    A("| Lean about the ankle, trunk pitch, knee bend, one-leg support, feet apart, swinging leg | run (static) |")
    A("| Sideways timing of one step: rigid body tipping about a foot edge from rest, for several stance widths, against the step timing of Li's recorded walk (`li_record_timing.py`) | run (estimate, not a simulation) |")
    A("| Time-stepped simulation, dynamics, controller, falling motion | not run |")
    A("| Passive joint stiffness from the toe springs, muscle damping | not computed (zero at rest) |")
    A("| Inertia effects during swinging | not computed |")
    A("")
    A("## 2. Sources")
    A("")
    A("- Body kinematics: the MuJoCo model named under `body_xml` in results.json, here `%s`." % os.path.basename(R["sources"]["body_xml"]))
    A("  Muscle settings: Li's own project file, `%s`." % R["sources"]["li_project"])
    A("- Muscles: Li's settings from that project file, evaluated with AnimatLab's equation (public source, commit in")
    A("  `animatlab_source_reference\\commit.txt`): steady tension = (Kse/(Kse+Kpe)) (Kpe (L - L0) + b TL(L)), with")
    A("  TL(L) = max(0, 1 - ((L - L0)/Lwidth)^2), b the sigmoid ceiling of each muscle, clamped to [0, MaximumTension].")
    A("- Li's replay: `DataTool_7.txt` in the same folder.")
    A("")
    A("## 3. Body")
    A("")
    A("| Quantity | Value |")
    A("|---|---|")
    A("| Mass, weight | %.3f kg, %.1f N |" % (b["total_mass_kg"], b["weight_N"]))
    A("| Trunk, each leg | %.3f kg, %.3f kg |" % (b["trunk_mass_kg"], b["one_leg_mass_kg"]))
    A("| Hip to knee, knee to ankle | %.3f m, %.3f m |" % (b["hip_to_knee_m"], b["knee_to_ankle_m"]))
    A("| Sole (heel pad back edge to toe pad front edge) | %.1f cm: %.1f cm behind to %.1f cm ahead of the ankle axis |" % (
        b["support_length_m"] * 100, -b["support_rear_of_ankle_m"] * 100, b["support_front_of_ankle_m"] * 100))
    A("| Foot width (contact pads), hips apart | %.1f cm, %.1f cm |" % (b["foot_width_m"] * 100, (b["hip_lateral_m"][1] - b["hip_lateral_m"][0]) * 100))
    A("| Ankle axes, sideways | left %.1f cm, right %.1f cm from the midline (%s) |" % (
        b["ankle_lateral_m"][0] * 100, b["ankle_lateral_m"][1] * 100,
        "mirror images" if abs(b["ankle_lateral_m"][0] + b["ankle_lateral_m"][1]) < 0.001 else "not mirror images"))
    A("| Joint limits (model angles) | hip %.0f to %+.0f, knee %.0f to %.0f, ankle %.0f to %.0f degrees |" % (
        b["joint_ranges_deg"]["hip_L"][0], b["joint_ranges_deg"]["hip_L"][1], b["joint_ranges_deg"]["knee_L"][0],
        b["joint_ranges_deg"]["knee_L"][1], b["joint_ranges_deg"]["ankle_L"][0], b["joint_ranges_deg"]["ankle_L"][1]))
    A("| Hip motion allowed | %.2f degrees of flexion (thigh forward) and %.2f of extension |" % (
        b["hip_flexion_allowed_deg"], b["hip_extension_allowed_deg"]))
    A("| Knee motion allowed | 0 to 60 degrees of flexion |")
    A("| Angles quoted | Knee and ankle figures in Sections 5 and 6 are the model's joint readings (zero is the model's own zero; the knee reads %.1f degrees of flexion there). Hip flexion and trunk pitch are always measured between the limb lines. |" % (R["reference_anat"]["knee_flex"] - ref["knee_flex_deg"]))
    A("| Joints that move sideways | none: every hinge axis lies in the fore-aft plane (largest off-plane part %.1e) |" % b["largest_offplane_joint_axis_part"])
    A("| Li's default pose (his project file) | weight %.1f cm behind the heel and %.1f cm behind the ankle axis |" % (
        R["li_default_pose"]["com_behind_heel_m"] * 100, -R["li_default_pose"]["com_minus_ankle_m"] * 100))
    A("")
    A("## 4. Muscles at the reference standing posture (left leg; right leg the same within 0.5 N)")
    A("")
    A("| Muscle | Pulls toward | Length (m) | Rest length (m) | Tension at full drive (N) | Moment arm (m) | Torque (N m) | Port's force (N) |")
    A("|---|---|---|---|---|---|---|---|")
    for r in R["T1"]:
        if r["side"] != "L":
            continue
        A("| %s | %s | %s | %s | %.0f | %s | %.1f | %.0f |" % (r["muscle"], r["pulls_toward"], f3(r["length_at_standing_m"]),
                                                              f3(r["L0_m"]), r["tension_full_drive_N"], f3(abs(r["moment_arm_m"])),
                                                              abs(r["torque_full_drive_Nm"]), r["port_force_full_activation_N"]))
    A("")
    rd, rs = R["reference_double"], R["reference_single"]
    A("Torque available per joint at full drive: hip %.1f N m (flexion) and %.1f N m (extension); knee %.1f and %.1f N m; ankle %.1f (dorsiflexion) and %.1f (plantarflexion)." % (
        rd["hip_L"]["cap_a"], rd["hip_L"]["cap_b"], rd["knee_L"]["cap_a"], rd["knee_L"]["cap_b"], rd["ankle_L"]["cap_a"], rd["ankle_L"]["cap_b"]))
    A("Tension time constant of Li's muscles (B/(Kse+Kpe)): %s ms." % ", ".join("%s %.1f" % (r["muscle"].replace("_L_", " "), r["tension_time_constant_ms"]) for r in R["T1"] if r["side"] == "L"))
    A("")
    A("## 5. Standing on two feet")
    A("")
    A("Reference posture: trunk upright, feet flat, every joint at least 1 degree inside its limits: knee reading %.1f degrees (%.1f degrees measured), ankle reading %.1f degrees, hip %.1f degrees of flexion." % (
        ref["knee_flex_deg"], R["reference_anat"]["knee_flex"], ref["q_ankle_deg"], ref["hip_flex_deg"]))
    A("Weight %.1f cm ahead of the ankle axis: %.1f cm behind the toes, %.1f cm ahead of the heel. Height of the weight %.3f m." % (
        ref["com_ahead_of_ankle_m"] * 100, ref["front_margin_m"] * 100, ref["rear_margin_m"] * 100, ref["com_height_m"]))
    A("")
    A("| Joint | Torque needed (N m) | Direction | Torque available (N m) | Ratio |")
    A("|---|---|---|---|---|")
    for j, nm in (("hip_L", "Hip"), ("knee_L", "Knee"), ("ankle_L", "Ankle")):
        A("| %s | %.1f | %s | %.1f | %.2f |" % (nm, rd[j]["need"], rd[j]["need_dir"], rd[j]["cap"], rd[j]["cap"] / rd[j]["need"]))
    A("")
    tight = min(("hip_L", "knee_L", "ankle_L"), key=lambda j: rd[j]["cap"] / rd[j]["need"])
    A("Result: %s. The tightest joint is the %s (ratio %.2f)." % (
        "Li's muscles hold the upright two-foot posture at every joint" if R["reference"]["dbl_all_within"]
        else "Li's muscles do not hold the upright two-foot posture at every joint", tight.split("_")[0], rd[tight]["cap"] / rd[tight]["need"]))
    A("")
    A("Upright trunk with both feet flat is possible only with these joint angles:")
    A("")
    A("- Knee reading: %s degrees." % sp(R["upright_trunk_knee_range_deg"]))
    A("- Ankle: %s degrees." % sp(R["upright_trunk_ankle_range_deg"]))
    ua = R["upright_admissible_com_ahead_of_ankle_m"]
    A("- Weight: %s cm ahead of the ankle axis, that is %.1f cm ahead of the heel to %.1f cm behind the toes." % (
        sp([v * 100 for v in ua]), (ua[0] - b["support_rear_of_ankle_m"]) * 100, (b["support_front_of_ankle_m"] - ua[1]) * 100))
    A("")
    A("## 6. How far it can lean, how far the joints can move (fore-aft)")
    A("")
    A("- Weight may sit anywhere from %.1f cm behind to %.1f cm ahead of the ankle axis (%.1f cm of sole)." % (
        -b["support_rear_of_ankle_m"] * 100, b["support_front_of_ankle_m"] * 100, b["support_length_m"] * 100))
    A("- The back ankle muscle holds the weight up to %.1f cm ahead of the ankle axis on two feet and %.1f cm on one foot." % (
        R["ankle_hold_m"]["two_feet"] * 100, R["ankle_hold_m"]["one_foot"] * 100))
    A("- A rigid lean about the ankle tilts the trunk one degree per degree and moves the weight %.1f cm per degree." % L["com_travel_cm_per_deg"])
    def how_far(direction, key):                       # degrees of lean after which that condition fails; None = it never fails
        v = L[direction]["limit_ankle_deg"][key]
        return "never fails inside the ankle range" if not isinstance(v, float) else "%.1f degrees after which it fails" % abs(v - ref["q_ankle_deg"])
    for direction, word in (("forward", "Forward"), ("backward", "Backward")):
        A("- From the reference posture: %s lean of %s degrees of ankle rotation, stopped by %s. Weight over the sole: %s; torque of all muscles "
          "sufficient on two feet: %s; on one foot: %s; the ankle joint allows %.1f degrees." % (
              word.lower(), f1(L[direction]["ankle_travel_deg"]),
              "the ankle joint limit" if L[direction]["stopped_by_ankle_joint_limit"] else "the muscles or the sole edge (" + ", ".join(L[direction]["binding"]) + ")",
              how_far(direction, "com_over_support"), how_far(direction, "dbl_all_within"), how_far(direction, "sgl_all_within"),
              abs(L[direction]["limit_ankle_deg"]["ankle_joint_limit"] - ref["q_ankle_deg"])))
        A("  At the end of the %s lean the weight is %.1f cm ahead of the ankle axis, %.1f cm behind the heel and %.1f cm ahead of the toes; the trunk is at %+.1f degrees." % (
            direction, L[direction]["com_ahead_of_ankle_reached_m"] * 100, L[direction]["rear_margin_reached_m"] * 100,
            L[direction]["front_margin_reached_m"] * 100, L[direction]["trunk_pitch_reached_deg"]))
    A("- Hip extensor with the legs at the reference angles: it still gives torque down to a trunk pitch of %s degrees (grid step 2.5). At the reference its length is %.3f m; it goes slack when shortened past %.3f m." % (
        f1(R["trunk_pitch_with_hip_extensor_active_at_reference_leg_deg"][0]), R["hip_extensor_length_at_reference_m"], R["hip_extensor_slack_length_m"]))
    A("- With hip and knee held at the reference angles, the ankle's whole range (%.0f degrees) pitches the trunk between %s degrees and changes the hip height between %s m." % (
        b["joint_ranges_deg"]["ankle_L"][1] - b["joint_ranges_deg"]["ankle_L"][0],
        "%+.1f and %+.1f" % tuple(L["ankle_range_total_deg"]["trunk_pitch"]),
        "%.3f and %.3f" % tuple(L["ankle_range_total_deg"]["hip_height_m"])))
    A("")
    A("Joint travel while standing on two feet (feet flat, weight over the sole, hip in range, torque sufficient):")
    A("")
    A("- Knee reading: %s degrees." % sp(R["standing_knee_flex_range_deg"]))
    A("- Ankle: %s degrees." % sp(R["standing_ankle_range_deg"]))
    A("- Trunk pitch: %s degrees (negative is backward)." % sp(R["standing_trunk_pitch_range_deg"]))
    A("- Weight: %s cm ahead of the ankle axis." % sp([v * 100 for v in R["standing_com_range_ahead_of_ankle_m"]]))
    A("- With the leg held at the reference angles, the trunk can pitch %s degrees; beyond that the hip reaches a limit." % sp(R["trunk_pitch_range_at_reference_leg_deg"]))
    A("")
    A("## 7. Sideways")
    A("")
    A("- On two feet the weight can move %s cm and %s cm sideways before passing a foot edge: %s degrees and %s degrees of tilt." % (
        f1(lat["double_margin_m"][0] * 100), f1(lat["double_margin_m"][1] * 100), f2(lat["double_margin_deg"][0]), f2(lat["double_margin_deg"][1])))
    A("- A rigid sideways tilt of 5 degrees changes every muscle length by %.1e m: no muscle can act against a sideways tilt." % lat["tendon_change_under_rigid_sideways_tilt_5deg_m"])
    A("- On the left foot alone the weight starts %.1f cm outside the foot (inner edge %.1f cm from the midline); it would need %.1f degrees of sideways lean just to be over that foot." % (
        -lat["single_left_margin_m"][1] * 100, b["left_foot_y_m"][1] * 100, -lat["single_left_margin_deg"][1]))
    A("- Time for an unchecked sideways lean to grow to the foot edge, with no control: %s. Fall time constant sqrt(h/g) = %.2f s." % (
        ", ".join("%s s from %s degrees" % (f2(v), k) for k, v in lat["time_for_an_unchecked_lean_to_reach_the_edge_s"].items()), lat["fall_time_constant_s"]))
    A("- Muscles develop tension with time constants of 5 to 12 ms (Section 4), far faster than the %.2f s fall time." % lat["fall_time_constant_s"])
    LT = R["lateral_timing"]
    lsw, rsw = LT["left_stance"], LT["right_stance"]
    A("")
    A("Timing of one step, sideways (rigid-body estimate: the body tips about the inner edge of the stance foot, the weight "
      "starts at rest %.1f cm beside that edge, feet %.0f cm wide with their centers %.0f cm apart, weight height %.3f m):" % (
          LT["start_offset_m"][0] * 100, LT["pad_width_m"] * 100, LT["stance_width_m"] * 100, LT["weight_height_m"]))
    A("")
    A("- Weight reaches the near edge of the other foot after %.2f s, its middle after %.2f s, its far edge after %.2f s (left foot carrying the body; right foot carrying: %.2f, %.2f, %.2f s)." % (
        lsw["inner_edge_s"], lsw["middle_s"], lsw["outer_edge_s"], rsw["inner_edge_s"], rsw["middle_s"], rsw["outer_edge_s"]))
    A("- So the other foot must come down about %.1f to %.1f s after the first foot lifts. Earlier and the weight is still inside it; later and the weight has passed it." % (
        lsw["inner_edge_s"], lsw["outer_edge_s"]))
    lr = LT["li_record"]
    if lr:
        wl = LT["weight_travel_at_li_swing_m"]
        near = [v * 100 for v in wl["right_foot_carries_m"] + wl["left_foot_carries_m"]]
        A("- Li's own recording (%s): step period %.2f to %.2f s (left foot %.2f to %.2f s, right foot %.2f to %.2f s); stance %.2f to %.2f s; swing after lift-off %.2f to %.2f s (left foot %.2f to %.2f s, right foot %.2f to %.2f s). Each foot has two contact channels, foot and toe, and a foot is down while either reports contact. One channel alone reports 0.56 to 0.72 s of stance per step; that reading is not used. The estimate puts the weight %.1f to %.1f cm toward the next foot when it comes down; that foot spans %.0f to %.0f cm." % (
            lr["source"], min(lr["L"]["step_period_s"][0], lr["R"]["step_period_s"][0]), max(lr["L"]["step_period_s"][1], lr["R"]["step_period_s"][1]),
            lr["L"]["step_period_s"][0], lr["L"]["step_period_s"][1], lr["R"]["step_period_s"][0], lr["R"]["step_period_s"][1],
            min(lr["L"]["stance_s"][0], lr["R"]["stance_s"][0]), max(lr["L"]["stance_s"][1], lr["R"]["stance_s"][1]),
            wl["swing_min_s"], wl["swing_max_s"], lr["L"]["swing_s"][0], lr["L"]["swing_s"][1], lr["R"]["swing_s"][0], lr["R"]["swing_s"][1],
            min(near), max(near), LT["start_offset_m"][0] * 100, (LT["start_offset_m"][0] + LT["pad_width_m"]) * 100))
    A("- Stance width changes the latest time, not the earliest (feet %.0f cm wide, symmetric about the weight):" % (LT["pad_width_m"] * 100))
    A("")
    A("| Stance (distance between foot centers) | Other foot's near edge | Middle | Far edge |")
    A("|---|---|---|---|")
    for r in LT["stance_width_table"]:
        A("| %.0f cm | %s | %s | %s |" % (r["stance_width_m"] * 100, *(
            ("%.2f s" % r[k]) if r.get(k) is not None else "weight starts outside the stance foot" for k in ("inner_edge_s", "middle_s", "outer_edge_s"))))
    A("")
    A("- This is an estimate for a rigid body tipping about a foot edge from rest, not a simulation.")
    A("")
    adm = [r for r in R["T5"] if r["admissible"]]
    A("## 8. One leg, and gait")
    A("")
    A("One-leg support in the fore-aft plane (the other leg lifted with its hip 8 degrees and knee 30 degrees off their zero settings; grid steps: ankle reading 0.5, trunk pitch 2.5 degrees):")
    A("")
    A("- Admissible postures: %d of %d." % (len(adm), len(R["T5"])))
    if adm:
        best = max(adm, key=lambda r: r["min_ratio"])
        A("- Leg within %s degrees of vertical (hip ahead of the ankle), trunk pitched %s degrees, stance knee bent %s degrees, weight %s cm ahead of the ankle axis." % (
            f1(max(abs(v) for v in [min(r["leg_inclination_deg"] for r in adm), max(r["leg_inclination_deg"] for r in adm)])),
            sp([min(r["trunk_pitch_deg"] for r in adm), max(r["trunk_pitch_deg"] for r in adm)]),
            "(readings) " + sp([min(r["stance_knee_flex_deg"] for r in adm), max(r["stance_knee_flex_deg"] for r in adm)]),
            "%s" % sp([min(r["com_ahead_of_ankle_m"] for r in adm) * 100, max(r["com_ahead_of_ankle_m"] for r in adm) * 100])))
        A("- Best margins in that set (trunk %.1f degrees, leg %.1f degrees): hip %.1f of %.1f N m, knee %.1f of %.1f N m, ankle %.1f of %.1f N m." % (
            best["trunk_pitch_deg"], best["leg_inclination_deg"], best["hip_need_Nm"], best["hip_cap_Nm"], best["knee_need_Nm"],
            best["knee_cap_Nm"], best["ankle_need_Nm"], best["ankle_cap_Nm"]))
    A("- In the reference two-foot posture with the weight on one foot: %s." % (
        "every joint holds; the ankle needs %.1f N m and has %.1f N m" if R["reference"]["sgl_all_within"]
        else "the ankle falls short: %.1f N m needed, %.1f N m available") % (rs["ankle_L"]["need"], rs["ankle_L"]["cap"]))
    A("- In three dimensions one-leg support is not possible without something holding the trunk sideways (Section 7).")
    A("")
    T6 = R["T6"]
    evr = [r for r in T6 if r["holds_every"]]
    sor = [r for r in T6 if r["holds_some"]]

    def rg(r, name):
        return ("%.1f to %.1f" % (r["some_%s_min_deg" % name], r["some_%s_max_deg" % name])) if r.get("some_%s_min_deg" % name) is not None else "none"

    A("Two feet apart along the line of walking (both feet flat, every joint inside its range, trunk pitch and knees free):")
    A("")
    A("The weight can be shared between the two feet in many ways. A posture holds when at least one sampled sharing "
      "keeps each foot's pressing point inside its sole and every joint within its muscle torque. Trunk pitch, knee "
      "flexion and hip flexion are measured degrees, forward flexion positive; the knee reads %.1f degrees more than its "
      "joint reading." % (R["reference_anat"]["knee_flex"] - ref["knee_flex_deg"]))
    A("")
    A("| Feet apart | Weight over the soles | Hold | Rear knee flexion | Front knee flexion | Rear hip flexion | Front hip flexion | Trunk pitch | Tightest available over needed |")
    A("|---|---|---|---|---|---|---|---|---|")
    shown = [r for r in T6 if r["weight_over_soles"] > 0]
    rest = [r for r in T6 if r["weight_over_soles"] == 0]
    for r in shown + rest[:1]:
        A("| %.0f cm | %d | %d | %s | %s | %s | %s | %s | %s |" % (
            r["step_m"] * 100, r["weight_over_soles"], r["holds_some_n"], rg(r, "rear_knee"), rg(r, "front_knee"),
            rg(r, "rear_hip_flex"), rg(r, "front_hip_flex"), rg(r, "trunk_pitch"),
            ("%.2f" % r["best_some_ratio_any"]) if r["holds_some"] else "none"))
    if rest:
        A("")
        A("- From %.0f cm on, no posture on the grid keeps every joint inside its range with the weight over the soles." % (rest[0]["step_m"] * 100))
    if sor:
        g = max(sor, key=lambda r: r["step_m"])
        A("- Holds up to %.0f cm between the feet (grid steps: 5 cm, 5 degrees of trunk pitch, 5 degrees of knee flexion, "
          "2.5 degrees of ankle angle). At that separation the posture with the largest torque margin has trunk pitch "
          "%.1f degrees, knee flexion %.1f degrees (rear leg) and %.1f degrees (front leg), hip flexion %.1f and %.1f "
          "degrees, and %.0f percent of the weight on the rear foot. Its tightest joint is the %s (%.1f of %.1f N m, %s)." % (
              g["step_m"] * 100, g["best_some_trunk_pitch_deg"], g["best_some_rear_knee_flex_deg"],
              g["best_some_front_knee_flex_deg"], g["best_some_rear_hip_flex_deg"], g["best_some_front_hip_flex_deg"],
              g["best_some_best_load_on_rear_foot"] * 100, g["best_some_tightest"], g["best_some_tightest_need_Nm"],
              g["best_some_tightest_cap_Nm"], g["best_some_tightest_dir"]))
        z = [r for r in T6 if r["step_m"] == 0.0][0]
        A("- Feet together on the same grid: of %d postures, %d keep every joint inside its range, %d of those put the weight over the soles, and %d of those hold." % (
            z["postures_tried"], z["joints_in_range"], z["weight_over_soles"], z["holds_some_n"]))
    else:
        A("- No separation holds on this grid.")
    if evr:
        A("- Holds under every sampled load sharing up to %.0f cm between the feet." % (max(r["step_m"] for r in evr) * 100))
    else:
        A("- No separation holds under every sampled load sharing, the feet together included: with one foot pressing at "
          "its heel and the other at its toes an ankle is asked for more than its muscles give.")
    A("- Not covered: a foot on its toes or heel only, a foot not level.")
    A("")
    A("Holding the swinging leg against gravity (left leg carries the body):")
    A("")
    A("| Swing hip flexion | Swing knee flexion | Hip torque needed (N m) | Hip available (N m) | Knee needed (N m) | Knee available (N m) | Inside joint limits |")
    A("|---|---|---|---|---|---|---|")
    for r in R["T7"]:
        A("| %.1f | %.1f | %.1f | %.1f | %.1f | %.1f | %s |" % (r["swing_hip_flex_deg"], r["swing_knee_flex_deg"], r["hip_need_Nm"],
                                                                r["hip_cap_Nm"], r["knee_need_Nm"], r["knee_cap_Nm"],
                                                                "at a limit" if r["at_limit"] else ("yes" if r["ranges_ok"] else "no")))
    A("")
    A("Li's replay (`DataTool_7.txt`): %.2f m of travel in %.1f s, %.2f m/s over 2 to 8 s; trunk height %.3f to %.3f m. Step timing is read from the same file by `li_record_timing.py` (`tables\\T9_li_record_timing.csv`)." % (
        R["replay"]["travel_m"], R["replay"]["duration_s"], R["replay"]["speed_2_to_8_mps"], R["replay"]["height_min_m"], R["replay"]["height_max_m"]))
    A("")
    A("## 9. Limits of this analysis")
    A("")
    A("- Static only. It says whether the muscles can hold a posture, not whether the controller can find or keep it.")
    A("- All torque figures use Li's own muscle settings. The walker project's settings and the MuJoCo port give other values (Section 10).")
    A("- The sideways timing is a rigid-body estimate from rest. A step that starts with sideways velocity, and the impact at touchdown, are not computed.")
    A("- Feet apart is judged with both feet flat and level and the trunk free to pitch from -30 to +30 degrees. A foot on its toes or heel only is not covered.")
    A("- The weight sharing between the feet is sampled at five points of each sole.")
    A("- One-leg support is judged in the fore-aft plane; sideways it fails for every posture.")
    A("- Posture families and their steps are listed above; narrower families between grid points are not resolved.")
    A("- The body model is the one named under body_xml in results.json; its conversion is the responsibility of the builder, not of this analysis.")
    A("- The toe springs are not evaluated; at the aligned toe angle their force is negligible.")
    A("")
    A("## 10. Side findings about the MuJoCo port (outside the request; nothing changed)")
    A("")
    A("- Force scale. The port sets each muscle's force to AnimatLab's MaximumTension and writes the resting-length window into MuJoCo's")
    A("  control range. Measured on a one-muscle test model, MuJoCo 2.3.7 then computes 2.5 to 4.6 times the stated peak tension")
    A("  at the standing lengths and does not bring the force to zero at the window ends. AnimatLab's MaximumTension is only an upper clamp;")
    A("  the active tension is set by each muscle's sigmoid ceiling and the stiffness ratio (Section 4).")
    A("- Strength assignment. Each row compares the muscle on one attachment path in Li's project with the muscle on the same")
    A("  path in the walker project the port was made from. The ceiling is the sigmoid setting that sets the active tension;")
    A("  the clamp is AnimatLab's MaximumTension.")
    A("")
    A("| Attachments | Li's muscle | Li: ceiling, clamp (N) | Walker project's muscle | Walker: ceiling, clamp (N) | Changes from Li's |")
    A("|---|---|---|---|---|---|")
    for r in R["assignment_differences"]:
        A("| %s | %s | %.0f, %.0f | %s | %.0f, %.0f | %s |" % (
            r["attachments"], r["li_muscle"], r["li_ceiling_N"], r["li_clamp_N"], r["walker_muscle"], r["walker_ceiling_N"],
            r["walker_clamp_N"], r["changes"]))
    A("")
    wd, ws = R["walker_assignment"]["double"], R["walker_assignment"]["single"]
    A("- Evaluated at the reference posture of Section 5 with the walker project's settings. Two feet: hip %.1f of %.1f N m (%s), knee %.1f of %.1f N m (%s), ankle %.1f of %.1f N m (%s). %s." % (
        wd["hip_L"]["need"], wd["hip_L"]["cap"], wd["hip_L"]["need_dir"], wd["knee_L"]["need"], wd["knee_L"]["cap"], wd["knee_L"]["need_dir"],
        wd["ankle_L"]["need"], wd["ankle_L"]["cap"], wd["ankle_L"]["need_dir"],
        "Every joint is within its torque." if R["walker_assignment"]["all_within_double"] else "Not within torque: %s" % ", ".join(
            "%s %s needs %.1f of %.1f N m" % ("left" if k.endswith("_L") else "right", k.split("_")[0], v["need"], v["cap"])
            for k, v in wd.items() if v["need"] > v["cap"] + 1e-9)))
    back = [r for r in R["assignment_differences"] if r["attachments"].startswith("foot_L_b")]
    if back:
        A("- Standing needs the back ankle muscle. On that path Li's project has a %.0f N ceiling and the walker project %.0f N." % (
            back[0]["li_ceiling_N"], back[0]["walker_ceiling_N"]))
    pt, rd2 = R["walker_assignment"]["port"], R["reference_double"]
    A("- Three muscle models on the same body at the reference posture. Needed: hip %.1f, knee %.1f, ankle %.1f N m." % (
        rd2["hip_L"]["need"], rd2["knee_L"]["need"], rd2["ankle_L"]["need"]))
    A("")
    A("| Muscle model | Hip available | Knee available | Ankle available | Holds the posture |")
    A("|---|---|---|---|---|")
    A("| Li's settings, AnimatLab's equation | %.1f | %.1f | %.1f | %s |" % (
        rd2["hip_L"]["cap"], rd2["knee_L"]["cap"], rd2["ankle_L"]["cap"], "yes" if R["reference"]["dbl_all_within"] else "no"))
    A("| Walker project's settings, AnimatLab's equation | %.1f left, %.1f right | %.1f | %.1f | %s |" % (
        wd["hip_L"]["cap"], wd["hip_R"]["cap"], wd["knee_L"]["cap"], wd["ankle_L"]["cap"],
        "yes" if R["walker_assignment"]["all_within_double"] else "no, the ankle is short"))
    has_port = bool(np.isfinite(R["walker_assignment"]["port_ankle_ratio"]))     # false when the model has no MuJoCo muscles
    if has_port:
        A("| MuJoCo port as built | %.1f | %.1f | %.1f | %s |" % (
            pt["hip"]["extension"], pt["knee"]["extension"], pt["ankle"]["extension"],
            "yes, ratio %.2f" % R["walker_assignment"]["port_ankle_ratio"]))
    else:
        A("| MuJoCo port as built | not measured in this run | not measured in this run | not measured in this run | (this model has no MuJoCo muscles) |")
    A("")
    if has_port:
        A("The port's muscles are stronger than the AnimatLab muscles on the same attachment paths, by factors of %s." % " to ".join(
            "%.1f" % v for v in sorted(v for v in R["walker_assignment"]["port_over_li_per_path"].values() if v is not None)[::max(1, len(R["walker_assignment"]["port_over_li_per_path"]) - 1)]))
    A("- Boxes. AnimatLab's box tags map Length to x, Width to z, and Height to y. The port read Width as y and Height as z, so the thigh and")
    A("  shin boxes are 42 cm bars along the hinge axis that overlap between the legs (the known 3.4 kN wedging, knob `legcoll`), and the")
    A("  toe contact pad is an upright blade. The thigh and shin rotational inertia about the swing axis is 35 to 36 times smaller than the")
    A("  boxes in Li's project give (`probe_boxes.py`).")
    A("- Ankle axes of the model of this run: left %.1f cm, right %.1f cm from the midline (port file: left 2.7 cm, right 9.3 cm)." % (
        R["body"]["ankle_lateral_m"][0] * 100, R["body"]["ankle_lateral_m"][1] * 100))
    A("")
    A("## Files")
    A("")
    A("`li_statics.py` (this analysis), `compare_aproj.py`, `probe_muscle_law.py`, `probe_boxes.py`, `inspect_replay2.py`,")
    A("`aproj_compare.json`, `results.json`, `tables\\T*.csv`, `animatlab_source_reference\\`.")
    (OUT / "RESULTS.md").write_text("\n".join(o) + "\n", encoding="utf-8")


def main():
    R = {"sources": {"body_xml": str(XML), "li_project": CMP["li"]["aproj"], "w2l_project": CMP["w2l"]["aproj"]}}
    R["body"] = body_facts()
    grid = sym_grid()
    inv_worst = max(r["inverse_check_Nm"] for r in grid)
    # reference posture: trunk upright, center of mass closest to the middle of the support, all in range and in torque
    R["grid_rows_not_converged"] = sum(1 for r in grid if not r["hip_converged"])
    grid = [r for r in grid if r["hip_converged"]]
    up = [r for r in grid if abs(r["trunk_pitch_deg"]) < 1e-9 and r["hip_in_range"]]
    feas_up = [r for r in up if r["com_over_support"] and r["dbl_all_within"]]
    # reference: upright trunk, admissible, every joint at least 1 degree inside its limits, weight nearest the middle of the foot
    ref = min((r for r in feas_up if r["inside_limits_1deg"]), key=lambda r: abs(r["com_ahead_of_ankle_m"] - X_MID))
    R["upright_admissible_com_ahead_of_ankle_m"] = span([r["com_ahead_of_ankle_m"] for r in feas_up])
    ref_sgl_ok = ref["sgl_all_within"]

    def clean(r, drop=("_d", "qk_rad", "qa_rad", "qh_rad")):
        return {k: v for k, v in r.items() if k not in drop}

    R["inverse_check_worst_Nm"] = inv_worst
    R["grid_rows"] = len(grid)
    R["reference"] = clean(ref)
    R["reference_q_deg"] = {j: math.degrees(ref["_d"].qpos[QADR[j]]) for j in JOINTS}
    R["reference_anat"] = anat(ref["_d"])
    R["reference_double"] = ref["_d"] and report(ref["_d"], {"L": W / 2, "R": W / 2})["named"]
    R["reference_single"] = report(ref["_d"], {"L": W})["named"]
    R["T1"] = muscles_table(ref["_d"])
    R["grid_csv"] = "tables\\T3_symmetric_postures.csv"
    table("T3_symmetric_postures", [clean(r) for r in grid])

    # joint travel while standing on two feet (center of mass over the support, hip in range, torque sufficient)
    ok2 = [r for r in grid if r["com_over_support"] and r["hip_in_range"] and r["dbl_all_within"]]
    ok1 = [r for r in grid if r["com_over_support"] and r["hip_in_range"] and r["sgl_all_within"]]
    R["standing_knee_flex_range_deg"] = span([r["knee_flex_deg"] for r in ok2]) if ok2 else None
    R["standing_ankle_range_deg"] = span([r["q_ankle_deg"] for r in ok2]) if ok2 else None
    R["standing_trunk_pitch_range_deg"] = span([r["trunk_pitch_deg"] for r in ok2]) if ok2 else None
    R["standing_com_range_ahead_of_ankle_m"] = span([r["com_ahead_of_ankle_m"] for r in ok2]) if ok2 else None
    R["upright_trunk_knee_range_deg"] = span([r["knee_flex_deg"] for r in feas_up]) if feas_up else None
    R["upright_trunk_ankle_range_deg"] = span([r["q_ankle_deg"] for r in feas_up]) if feas_up else None
    # at the reference knee and ankle: trunk pitch range
    same_leg = [r for r in ok2 if abs(r["knee_flex_deg"] - ref["knee_flex_deg"]) < 1e-9 and abs(r["q_ankle_deg"] - ref["q_ankle_deg"]) < 1e-9]
    R["trunk_pitch_range_at_reference_leg_deg"] = span([r["trunk_pitch_deg"] for r in same_leg]) if same_leg else None
    leg_rows = [r for r in grid if abs(r["knee_flex_deg"] - ref["knee_flex_deg"]) < 1e-9
                and abs(r["q_ankle_deg"] - ref["q_ankle_deg"]) < 1e-9]
    act = [r for r in leg_rows if r["hip_cap_extension_Nm"] >= 0.5]
    R["trunk_pitch_with_hip_extensor_active_at_reference_leg_deg"] = span([r["trunk_pitch_deg"] for r in act]) if act else None
    R["hip_extensor_slack_length_m"] = min(mu["L0"] - mu["Lw"] for mu in MUS if mu["name"] == "hip_L_stance")
    R["hip_extensor_length_at_reference_m"] = ref["hip_stance_length_m"]
    # sagittal one-leg (sagittally) supportable postures: count and ranges
    R["single_sagittal_knee_range_deg"] = span([r["knee_flex_deg"] for r in ok1]) if ok1 else None
    lean_rows, lean = lean_scan(ref)
    R["lean"] = lean
    R["T5"] = single_support(ref)
    R["T6"] = feet_apart(ref)
    R["T7"] = swing_leg(ref)
    R["assignment_differences"] = assignment_differences()
    R["walker_assignment"] = walker_assignment_check(ref)
    R["lateral"] = lateral(ref)
    R["lateral_timing"] = lateral_timing(ref)
    R["li_default_pose"] = li_default_pose()
    ank = ref["_d"] and report(ref["_d"], {"L": W})["named"]["ankle_L"]
    R["ankle_hold_m"] = {"one_foot": ank["cap_b"] / W, "two_feet": ank["cap_b"] / (W / 2),
                         "note": "how far ahead of the ankle axis the back ankle muscle can hold the weight"}
    R["grid_total"] = len(grid) + R["grid_rows_not_converged"]
    R["replay"] = replay_facts()
    (OUT / "results.json").write_text(json.dumps(R, indent=1, default=float), encoding="utf-8")
    write_md(R)

    f1 = lambda x: "%.1f" % x
    f2 = lambda x: "%.2f" % x
    f3 = lambda x: "%.3f" % x
    b = R["body"]
    print("BODY", json.dumps({k: v for k, v in b.items()}, default=float)[:1500])
    print("inverse check worst over the grid (N m):", inv_worst)
    print("JRANGE", {k: tuple(round(x, 6) for x in v) for k, v in JRANGE.items()}, "grid total", R["grid_total"])
    print("REFERENCE", json.dumps(R["reference"], default=float))
    print("reference q", R["reference_q_deg"], "\nreference anat", R["reference_anat"])
    print("DOUBLE", {k: (round(v["need"], 2), round(v["cap"], 2), v["need_dir"]) for k, v in R["reference_double"].items()})
    print("SINGLE", {k: (round(v["need"], 2), round(v["cap"], 2), v["need_dir"]) for k, v in R["reference_single"].items()})
    print("travel knee", R["standing_knee_flex_range_deg"], "ankle", R["standing_ankle_range_deg"], "trunk", R["standing_trunk_pitch_range_deg"],
          "com", R["standing_com_range_ahead_of_ankle_m"], "upright knee", R["upright_trunk_knee_range_deg"],
          "upright ankle", R["upright_trunk_ankle_range_deg"], "pitch at ref leg", R["trunk_pitch_range_at_reference_leg_deg"])
    for k in ("forward", "backward"):
        print("LEAN", k, json.dumps({kk: vv for kk, vv in lean[k].items() if kk != "limit_ankle_deg"}, default=float),
              {kk: (round(vv, 2) if isinstance(vv, float) else vv) for kk, vv in lean[k]["limit_ankle_deg"].items()})
    print("LATERAL", json.dumps(R["lateral"], default=float))
    print("LI DEFAULT", json.dumps(R["li_default_pose"], default=float))
    print("T1")
    for r in R["T1"]:
        print("  ", r["muscle"], r["pulls_toward"], "L", f3(r["length_at_standing_m"]), "T", f1(r["tension_full_drive_N"]), "arm", f3(r["moment_arm_m"]),
              "torque", f1(r["torque_full_drive_Nm"]), "port", f1(r["port_force_full_activation_N"]))
    print("T5 single")
    adm = [r for r in R["T5"] if r["admissible"]]
    print("   admissible one-leg postures (fore-aft plane): %d of %d" % (len(adm), len(R["T5"])))
    if adm:
        print("   leg inclination %s deg, trunk pitch %s deg, stance knee %s deg, weight ahead of ankle %s m, best ratio %.2f" % (
            span([r["leg_inclination_deg"] for r in adm]), span([r["trunk_pitch_deg"] for r in adm]),
            span([r["stance_knee_flex_deg"] for r in adm]), span([r["com_ahead_of_ankle_m"] for r in adm]),
            max(r["min_ratio"] for r in adm)))
        best = max(adm, key=lambda r: r["min_ratio"])
        for r in sorted(adm, key=lambda r: -abs(r["leg_inclination_deg"]))[:3] + [best]:
            print("      incl %.1f pitch %.1f knee %.1f ankle %.1f hipfl %.1f dorsi %.1f clear %.3f | hip %.1f/%.1f %s knee %.1f/%.1f %s ankle %.1f/%.1f %s ratio %.2f" % (
                r["leg_inclination_deg"], r["trunk_pitch_deg"], r["stance_knee_flex_deg"], r["q_ankle_deg"], r["hip_flex_deg"],
                r["ankle_dorsi_deg"], r["swing_foot_clearance_m"], r["hip_need_Nm"], r["hip_cap_Nm"], r["hip_dir"], r["knee_need_Nm"],
                r["knee_cap_Nm"], r["knee_dir"], r["ankle_need_Nm"], r["ankle_cap_Nm"], r["ankle_dir"], r["min_ratio"]))
    print("T6 feet apart")
    for r in R["T6"]:
        bs = " | best: ratio %.2f knee rear %.1f front %.1f hipfl rear %.1f front %.1f pitch %.1f load rear %.2f" % (
            r["best_some_ratio_any"], r["best_some_rear_knee_flex_deg"], r["best_some_front_knee_flex_deg"],
            r["best_some_rear_hip_flex_deg"], r["best_some_front_hip_flex_deg"], r["best_some_trunk_pitch_deg"],
            r["best_some_best_load_on_rear_foot"]) if r["holds_some"] else ""
        print("   step %.2f tried %d solved %d in range %d over soles %d every %d some %d%s" % (
            r["step_m"], r["postures_tried"], r["front_leg_solved"], r["joints_in_range"], r["weight_over_soles"],
            r["holds_every_n"], r["holds_some_n"], bs))
    for r in R["T6"]:
        if r["holds_some"] and r["step_m"] in (0.0, 0.2, 0.35):
            ks = sorted(k for k in r if k.startswith("best_some_") and k.endswith("_need_Nm") and "tightest" not in k and not (
                k.startswith("best_some_worst_") or k.startswith("best_some_best_")))
            print("   step %.2f best posture, most favorable sharing (ratio %.2f):" % (r["step_m"], r["best_some_ratio_any"]), "; ".join(
                "%s %.1f/%.1f %s" % (k[len("best_some_"):-8], r[k], r[k.replace("_need_Nm", "_cap_Nm")], r[k.replace("_need_Nm", "_dir")]) for k in ks))
            print("   step %.2f best posture, least favorable sharing (ratio %.2f):" % (r["step_m"], r["best_some_ratio_all"]), "; ".join(
                "%s %.1f/%.1f %s" % (k[len("best_some_worst_"):-8], r[k], r[k.replace("_need_Nm", "_cap_Nm")], r[k.replace("_need_Nm", "_dir")])
                for k in sorted(k for k in r if k.startswith("best_some_worst_") and k.endswith("_need_Nm"))))
    print("WALKER ASSIGNMENT at the reference:", {k: (round(v["need"], 2), round(v["cap"], 2), v["need_dir"]) for k, v in R["walker_assignment"]["double"].items()},
          "within", R["walker_assignment"]["all_within_double"])
    print("PORT at the reference:", R["walker_assignment"]["port"], "ankle ratio %.2f" % R["walker_assignment"]["port_ankle_ratio"],
          "port over Li per path", {k: round(v, 2) for k, v in R["walker_assignment"]["port_over_li_per_path"].items()})
    print("LATERAL TIMING", json.dumps({k: v for k, v in R["lateral_timing"].items() if k != "stance_width_table"}, default=float))
    for r in R["assignment_differences"]:
        print("   ", r["attachments"], r["li_muscle"], "->", r["walker_muscle"], "|", r["changes"])
    print("T7 swing")
    for r in R["T7"]:
        print("   hip flex %.1f knee flex %.1f: hip %.1f/%.1f %s knee %.1f/%.1f %s foot z %.3f within %s ranges %s" % (
            r["swing_hip_flex_deg"], r["swing_knee_flex_deg"], r["hip_need_Nm"], r["hip_cap_Nm"], r["hip_dir"], r["knee_need_Nm"], r["knee_cap_Nm"],
            r["knee_dir"], r["swing_foot_min_z_m"], r["swing_within"], r["ranges_ok"]))


if __name__ == "__main__":
    main()
