r"""Extra facts for the appendix section, from the same model file (w2l_li.xml) and the same muscle table.
Static evaluations only; nothing is stepped forward in time. Reads the saved tables of the static run.

    D:\Anaconda\envs\myo\python.exe -I li_extra_facts.py <static run folder> <results.json>

Writes tables\T10_muscle_active_range.csv and extra_facts.json in the run folder.
  1. For each muscle, the readings of its own joint over which its steady tension at full drive is above 0.5 N
     (a muscle attached across one joint has a length that depends on that joint alone).
  2. How far the shank leans with a level foot at each end of the ankle range, and at the reading that puts the foot at
     a right angle to the shank.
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
sys.path.insert(0, os.path.join(REPO, "Code", "MuJoCo_SNS", "spinal", "w2l_li"))
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import mujoco  # noqa: E402
from animatlab_muscle import limit_tension  # noqa: E402

OUT = sys.argv[1]
R = json.load(open(sys.argv[2], encoding="utf-8"))
W2L = os.path.join(REPO, "Code", "MuJoCo_SNS", "spinal", "w2l_li")
m = mujoco.MjModel.from_xml_path(os.path.join(W2L, "w2l_li.xml"))
tab = json.load(open(os.path.join(W2L, "w2l_li_muscles.json"), encoding="utf-8"))["muscles"]
d = mujoco.MjData(m)
J = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)
T = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_TENDON, n)
DEG = math.pi / 180.0
facts = {"model": os.path.join(W2L, "w2l_li.xml")}

# ------------------------------------------------------------------------------ 1. active range of each muscle
rows = []
for r in tab:
    jn = "%s_%s" % (r["name"].split("_")[0], r["name"].split("_")[1])
    j, t = J(jn), T(r["tendon"])
    lo, hi = np.degrees(m.jnt_range[j])
    grid = np.arange(lo, hi + 1e-9, 0.1)
    ten = []
    for a in grid:
        d.qpos[:] = 0.0
        d.qpos[m.jnt_qposadr[j]] = a * DEG
        mujoco.mj_kinematics(m, d)
        mujoco.mj_tendon(m, d)
        ten.append(float(d.ten_length[t]))
    ten = np.array(ten)
    act = r["sigmoid_b"] + r["sigmoid_d"]                               # ceiling of the stimulus-tension curve
    Tn = limit_tension(ten, np.full(len(ten), act), r["Kse"], r["Kpe"], r["L0"], r["Lwidth"], r["Tmax"])
    on = Tn > 0.5
    i0, i1 = (int(np.argmax(on)), int(len(on) - 1 - np.argmax(on[::-1]))) if on.any() else (None, None)
    imax = int(np.argmax(Tn))
    rows.append({"muscle": r["name"], "joint": jn, "joint_limit_low_deg": float(lo), "joint_limit_high_deg": float(hi),
                 "first_reading_with_tension_deg": float(grid[i0]) if i0 is not None else None,
                 "last_reading_with_tension_deg": float(grid[i1]) if i1 is not None else None,
                 "tension_at_low_limit_N": float(Tn[0]), "tension_at_high_limit_N": float(Tn[-1]),
                 "largest_tension_N": float(Tn[imax]), "reading_of_largest_tension_deg": float(grid[imax]),
                 "length_at_low_limit_m": float(ten[0]), "length_at_high_limit_m": float(ten[-1]),
                 "rest_length_m": r["L0"], "slack_length_m": r["L0"] - r["Lwidth"], "ceiling_N": act, "clamp_N": r["Tmax"]})
os.makedirs(os.path.join(OUT, "tables"), exist_ok=True)
with open(os.path.join(OUT, "tables", "T10_muscle_active_range.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
facts["muscle_active_range"] = rows
print("1. Joint readings over which each muscle still pulls at full drive (steady tension above 0.5 N)")
for x in rows:
    print("   %-15s %s readings %.1f..%.1f: pulls from %.1f to %.1f; tension %.0f N at the low limit, %.0f N at the high limit; largest %.0f N at %.1f" % (
        x["muscle"], x["joint"], x["joint_limit_low_deg"], x["joint_limit_high_deg"], x["first_reading_with_tension_deg"], x["last_reading_with_tension_deg"],
        x["tension_at_low_limit_N"], x["tension_at_high_limit_N"], x["largest_tension_N"], x["reading_of_largest_tension_deg"]))

# ------------------------------------------------------------------------------ 2. the ankle in Li's file
pitch = lambda v: math.degrees(math.atan2(v[2], v[0]))            # pitch in the sagittal plane, positive: front end up
d2 = mujoco.MjData(m)
res = {}
for a in (-20.0, -12.5, -5.0):
    d2.qpos[:] = 0.0
    d2.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]         # trunk upright, as in the static analysis
    d2.qpos[m.jnt_qposadr[J("ankle_L")]] = a * DEG
    d2.qpos[m.jnt_qposadr[J("ankle_R")]] = a * DEG
    mujoco.mj_kinematics(m, d2)
    sole = pitch(d2.geom_xmat[mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_GEOM, "foot_L_contact")].reshape(3, 3)[:, 0])
    lev = -sole                                                       # rotation about the lateral axis that levels the sole
    c, sn = math.cos(math.radians(lev)), math.sin(math.radians(lev))
    rot = lambda v: np.array([c * v[0] - sn * v[2], v[1], sn * v[0] + c * v[2]])
    sh = rot(d2.xanchor[J("ankle_L")] - d2.xanchor[J("knee_L")])
    lean = -math.degrees(math.atan2(sh[0], -sh[2]))                   # positive: ankle behind the knee (shank leaning back)
    res["%.1f" % a] = {"sole_pitch_deg_before_leveling": sole, "shank_lean_back_deg_with_level_foot": lean}
    print("2. ankle reading %+.1f: with a level foot the shank leans %+.2f degrees (positive: ankle behind the knee)" % (a, lean))
facts["ankle"] = {"range_deg": [float(np.degrees(m.jnt_range[J("ankle_L")][0])), float(np.degrees(m.jnt_range[J("ankle_L")][1]))],
                  "shank_lean_back_deg_with_level_foot": res}
ra = R["reference_anat"]
facts["reference"] = {"measured_dorsiflexion_minus_reading_deg": ra["ankle_dorsi"] - R["reference"]["q_ankle_deg"],
                      "measured_knee_flexion_minus_reading_deg": ra["knee_flex"] - R["reference"]["knee_flex_deg"],
                      "hip_flexion_measured_at_zero_reading_deg": R["body"]["spawn_attitude_level"]["anat"]["hip_flex"]}
json.dump(facts, open(os.path.join(OUT, "extra_facts.json"), "w", encoding="utf-8"), indent=1)
print("wrote", os.path.join(OUT, "extra_facts.json"))
