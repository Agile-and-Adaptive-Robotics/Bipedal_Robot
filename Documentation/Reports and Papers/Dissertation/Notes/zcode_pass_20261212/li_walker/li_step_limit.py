r"""Largest distance between the ankles of Li's walker with both feet flat, the hips level, and every joint inside its range.
Geometric only: no muscle torque is evaluated. Evaluated on the model itself (w2l_li.xml), one leg at a time.

For one leg and every setting of its hip, knee and ankle on a grid inside the ranges, the ankle position relative to the
hip joint and the foot pitch are read. A foot counts as flat when its pitch is within 0.05 degrees of level. The two feet
can then be a distance s apart, both flat, with the hips level, when the fore-aft offsets of the two ankles from the hips
differ by s and their heights below the hips agree within 0.5 mm. Two limits are reported:
  any posture: no condition on where the weight lies;
  weight over the soles: the rear ankle at most (weight ahead of the hips) + (back of the sole behind the ankle axis) ahead of
  the hips, and the front ankle at least (weight ahead of the hips) - (front of the sole ahead of the ankle axis) ahead of
  the hips, so that the weight stays inside the soles. The weight offset and the sole extents come from results.json of the
  static run on this model.

    D:\Anaconda\envs\myo\python.exe -I li_step_limit.py <output folder> <results.json of the static run>

Writes step_limit.json and tables\T12_leg_reach.csv in the output folder.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import mujoco  # noqa: E402

OUT = sys.argv[1]
RES = json.load(open(sys.argv[2], encoding="utf-8"))
assert RES["sources"]["body_xml"].endswith("w2l_li.xml"), "the sole extents must come from the run on w2l_li.xml"
m = mujoco.MjModel.from_xml_path(os.path.join(REPO, "Code", "MuJoCo_SNS", "spinal", "w2l_li", "w2l_li.xml"))
J = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)
G = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_GEOM, n)
rng = lambda n: np.degrees(m.jnt_range[J(n)])
HIP, KNEE, ANK = rng("hip_L"), rng("knee_L"), rng("ankle_L")
FLAT, LEVEL = 0.05, 0.0005                                           # degrees of foot pitch, m of height mismatch
GRID = dict(hip=0.5, knee=0.5, ankle=0.25)
TOE_FLAT = -2.0                                                      # toe reading that lines the toe box up with the foot box
d = mujoco.MjData(m)


def leg(qh, qk, qa):
    """(ankle ahead of the hip, ankle below the hip, foot pitch, thigh tilt) for one leg setting; None if the foot is not flat."""
    d.qpos[:] = 0.0
    d.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]              # trunk upright
    for jn, v in (("hip_L", qh), ("knee_L", qk), ("ankle_L", qa), ("hip_R", qh), ("knee_R", qk), ("ankle_R", qa),
                  ("toe_L", TOE_FLAT), ("toe_R", TOE_FLAT)):
        d.qpos[m.jnt_qposadr[J(jn)]] = math.radians(v)
    mujoco.mj_kinematics(m, d)
    ex = d.geom_xmat[G("foot_L")].reshape(3, 3)[:, 0]
    pitch = math.degrees(math.atan2(ex[2], ex[0]))
    if abs(pitch) > FLAT:
        return None
    hip, ank = d.xanchor[J("hip_L")], d.xanchor[J("ankle_L")]
    thigh = d.xanchor[J("knee_L")] - hip
    return float(ank[0] - hip[0]), float(hip[2] - ank[2]), pitch, math.degrees(math.atan2(thigh[0], -thigh[2]))


rows = []
for qh in np.arange(HIP[0], HIP[1] + 1e-9, GRID["hip"]):
    for qk in np.arange(KNEE[0], KNEE[1] + 1e-9, GRID["knee"]):
        for qa in np.arange(ANK[0], ANK[1] + 1e-9, GRID["ankle"]):
            r = leg(qh, qk, qa)
            if r:
                rows.append((qh, qk, qa) + r)
A = np.array(rows)
os.makedirs(os.path.join(OUT, "tables"), exist_ok=True)
with open(os.path.join(OUT, "tables", "T12_leg_reach.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["hip_reading_deg", "knee_reading_deg", "ankle_reading_deg", "ankle_ahead_of_hip_m", "ankle_below_hip_m", "foot_pitch_deg", "thigh_tilt_deg"])
    w.writerows(rows)
print("settings of one leg with a flat foot and every joint inside its range: %d (grid: hip %.2f, knee %.2f, ankle %.2f degrees)" % (
    len(A), GRID["hip"], GRID["knee"], GRID["ankle"]))
print("ankle ahead of the hip: %.2f to %.2f cm; below the hip: %.2f to %.2f cm" % (
    100 * A[:, 3].min(), 100 * A[:, 3].max(), 100 * A[:, 4].min(), 100 * A[:, 4].max()))


def largest(rear_ok, front_ok=None):
    """The pair of leg settings (rear, front) with the largest fore-aft offset whose heights below the hips agree."""
    best = None
    for r in A[rear_ok(A)]:                                         # rear leg: the ankle behind or little ahead of the hips
        near = A[(np.abs(A[:, 4] - r[4]) <= LEVEL) & (True if front_ok is None else front_ok(A))]   # front leg: same height below the hips
        if len(near) == 0:
            continue
        f = near[int(np.argmax(near[:, 3]))]
        if f[3] - r[3] > 0 and (best is None or f[3] - r[3] > best["separation_m"]):
            best = {"separation_m": float(f[3] - r[3]), "height_difference_m": float(abs(f[4] - r[4])), "rear": r, "front": f}
    return best


def describe(tag, b):
    out = {"separation_m": b["separation_m"], "height_difference_m": b["height_difference_m"]}
    print("\n%s: %.2f cm between the ankles (heights below the hips differ by %.2f mm)" % (tag, 100 * b["separation_m"], 1000 * b["height_difference_m"]))
    for side in ("rear", "front"):
        r = b[side]
        print("   %s leg: hip %.2f, knee %.2f, ankle %.2f degrees; ankle %+.2f cm ahead of the hip and %.2f cm below it; thigh tilted %+.2f degrees" % (
            side, r[0], r[1], r[2], 100 * r[3], 100 * r[4], r[6]))
        out[side + "_leg"] = dict(zip(("hip_deg", "knee_deg", "ankle_deg", "ankle_ahead_of_hip_m", "ankle_below_hip_m", "foot_pitch_deg", "thigh_tilt_deg"), map(float, r)))
    return out


dref = mujoco.MjData(m)
dref.qpos[:] = 0.0
dref.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]
for jn, v in RES["reference_q_deg"].items():
    dref.qpos[m.jnt_qposadr[J(jn)]] = math.radians(v)
mujoco.mj_kinematics(m, dref)
mujoco.mj_comPos(m, dref)
com_ahead_of_hips = float(dref.subtree_com[1][0] - dref.xanchor[J("hip_L")][0])
heel = -RES["body"]["support_rear_of_ankle_m"]                    # distance of the back of the sole behind the ankle axis; negative when it lies ahead
toes = RES["body"]["support_front_of_ankle_m"]
allow = com_ahead_of_hips + heel
print("\nwith the trunk upright the weight lies %.2f cm ahead of the hips; the back of the sole lies %.2f cm behind the ankle axis"
      " (negative: ahead of it) and its front %.2f cm ahead of it" % (100 * com_ahead_of_hips, 100 * heel, 100 * toes))
print("so the rear ankle may lie at most %+.2f cm ahead of the hips for the weight to stay inside the rear sole" % (100 * allow))
any_p = describe("ANY POSTURE", largest(lambda A_: np.ones(len(A_), bool)))
bal = describe("WEIGHT OVER THE SOLES", largest(lambda A_: A_[:, 3] <= allow + 1e-12,          # weight not behind the rear heel
                                                 lambda A_: A_[:, 3] + toes >= com_ahead_of_hips - 1e-12))   # and not beyond the front toes
out = {"grid_deg": GRID, "flat_foot_tolerance_deg": FLAT, "level_hips_tolerance_m": LEVEL,
       "weight_ahead_of_hips_m": com_ahead_of_hips, "heel_behind_ankle_m": heel, "toes_ahead_of_ankle_m": toes,
       "largest_ankle_distance_any_posture_m": any_p["separation_m"], "posture_any": any_p,
       "largest_ankle_distance_weight_over_soles_m": bal["separation_m"], "posture_weight_over_soles": bal,
       "note": "geometric limits; muscle torque is not evaluated here (the feet-apart family of the static analysis does that)"}
json.dump(out, open(os.path.join(OUT, "step_limit.json"), "w", encoding="utf-8"), indent=1)
print("\nwrote", os.path.join(OUT, "step_limit.json"))
