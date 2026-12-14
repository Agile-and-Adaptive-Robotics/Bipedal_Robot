"""Which condition fails just outside each range quoted in the appendix section. Reads the saved tables only.
D:\\Anaconda\\python.exe -I binding_flags.py"""
import csv
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
T = Path(r"D:\temp\zcode_pass_20261212\li_statics\tables")
FL = lambda v: v == "True"


def flags(r):
    return {"weight over sole": FL(r["com_over_support"]), "hip in range": FL(r["hip_in_range"]),
            "torque enough (two feet)": FL(r["dbl_all_within"]), "torque enough (one foot)": FL(r["sgl_all_within"])}


G = list(csv.DictReader(open(T / "T3_symmetric_postures.csv", encoding="utf-8")))
ok = [r for r in G if all(flags(r)[k] for k in ("weight over sole", "hip in range", "torque enough (two feet)"))]
print("standing rows", len(G), "admissible", len(ok))


def near(v, target, tol):
    return abs(float(v) - target) <= tol


print("\nTRUNK PITCH: admissible pitch range", min(float(r["trunk_pitch_deg"]) for r in ok), max(float(r["trunk_pitch_deg"]) for r in ok))
for side in ("back", "front"):
    target = -52.5 if side == "back" else 7.5
    step = -2.5 if side == "back" else 2.5
    just_out = [r for r in G if near(r["trunk_pitch_deg"], target + step, 0.01)]
    counts = {}
    for r in just_out:
        for k, v in flags(r).items():
            if not v:
                counts[k] = counts.get(k, 0) + 1
    print("  one step %s of the end (pitch %.1f): %d rows; failing: %s" % (side, target + step, len(just_out), counts))
    # the rows that reach the end itself: what are they like
    at = [r for r in ok if near(r["trunk_pitch_deg"], target, 0.01)]
    print("  rows at the end that are admissible: %d; knee %s..%s, ankle %s..%s" % (
        len(at), min(float(r["knee_flex_deg"]) for r in at) if at else None, max(float(r["knee_flex_deg"]) for r in at) if at else None,
        min(float(r["q_ankle_deg"]) for r in at) if at else None, max(float(r["q_ankle_deg"]) for r in at) if at else None))

print("\nKNEE: admissible knee range", min(float(r["knee_flex_deg"]) for r in ok), max(float(r["knee_flex_deg"]) for r in ok))
for k in (12.5, 57.5):
    rows = [r for r in G if near(r["knee_flex_deg"], k, 0.01)]
    counts = {}
    for r in rows:
        for kk, v in flags(r).items():
            if not v:
                counts[kk] = counts.get(kk, 0) + 1
    print("  knee %.1f: %d rows; failing: %s" % (k, len(rows), counts))

up = [r for r in G if abs(float(r["trunk_pitch_deg"])) < 1e-9 and FL(r["hip_in_range"]) and FL(r["com_over_support"]) and FL(r["dbl_all_within"])]
print("\nUPRIGHT admissible knee range", min(float(r["knee_flex_deg"]) for r in up), max(float(r["knee_flex_deg"]) for r in up))
for k in (15.0, 35.0):
    rows = [r for r in G if abs(float(r["trunk_pitch_deg"])) < 1e-9 and near(r["knee_flex_deg"], k, 0.01)]
    counts = {}
    for r in rows:
        for kk, v in flags(r).items():
            if not v:
                counts[kk] = counts.get(kk, 0) + 1
    print("  upright, knee %.1f: %d rows; failing: %s" % (k, len(rows), counts))

S = list(csv.DictReader(open(T / "T5_single_support.csv", encoding="utf-8")))
adm = [r for r in S if FL(r["admissible"])]
print("\nONE LEG admissible", len(adm), "of", len(S))
near_rows = [r for r in S if not FL(r["admissible"]) and 1.0 <= abs(float(r["leg_inclination_deg"])) <= 6.0 and FL(r["stance_ranges_ok"])
             and FL(r["com_over_support"]) and float(r["swing_foot_clearance_m"]) > 0.005]
ratio = lambda r: min(float(r["hip_cap_Nm"]) / max(float(r["hip_need_Nm"]), 1e-9), float(r["knee_cap_Nm"]) / max(float(r["knee_need_Nm"]), 1e-9),
                      float(r["ankle_cap_Nm"]) / max(float(r["ankle_need_Nm"]), 1e-9))
tight = {}
for r in near_rows:
    j = min(("hip", "knee", "ankle"), key=lambda j: float(r[j + "_cap_Nm"]) / max(float(r[j + "_need_Nm"]), 1e-9))
    tight[j] = tight.get(j, 0) + 1
print("  nearly admissible (leg 1 to 6 degrees from vertical, joints in range, weight over sole, foot clear): %d rows; tightest joint: %s; best ratio %.2f" % (
    len(near_rows), tight, max(ratio(r) for r in near_rows) if near_rows else None))
inside = [r for r in adm]
for j in ("hip", "knee", "ankle"):
    print("  admissible rows where %s is the tight joint: %d" % (j, sum(1 for r in inside if min(("hip", "knee", "ankle"), key=lambda q: float(r[q + "_cap_Nm"]) / max(float(r[q + "_need_Nm"]), 1e-9)) == j)))

P = list(csv.DictReader(open(T / "T6b_feet_apart_postures.csv", encoding="utf-8")))
for s in (0.35, 0.40, 0.45):
    rows = [r for r in P if abs(float(r["step_m"]) - s) < 1e-9 and FL(r["converged"])]
    out = {"front hip past flexion limit (> 11.85)": 0, "rear hip past extension limit (< -26.15)": 0, "ankle out": 0, "knee out": 0, "other hip": 0}
    for r in rows:
        fh, rh = float(r["front_hip_flex_deg"]), float(r["rear_hip_flex_deg"])
        if fh > 11.85:
            out["front hip past flexion limit (> 11.85)"] += 1
        elif rh < -26.15:
            out["rear hip past extension limit (< -26.15)"] += 1
        elif not (-20.001 <= float(r["rear_ankle_dorsi_deg"]) and True):
            out["ankle out"] += 1
    good = [r for r in rows if FL(r["ranges_ok"])]
    print("\nFEET APART %.2f m: solved %d, joints in range %d, weight over soles %d, holds %d; front hip > limit in %d, rear hip < limit in %d" % (
        s, len(rows), len(good), sum(1 for r in rows if FL(r["balanceable"])), sum(1 for r in rows if FL(r["holds_some"])),
        out["front hip past flexion limit (> 11.85)"], out["rear hip past extension limit (< -26.15)"]))
    if rows:
        print("   ranges among solved: front hip %.1f..%.1f, rear hip %.1f..%.1f" % (
            min(float(r["front_hip_flex_deg"]) for r in rows), max(float(r["front_hip_flex_deg"]) for r in rows),
            min(float(r["rear_hip_flex_deg"]) for r in rows), max(float(r["rear_hip_flex_deg"]) for r in rows)))
