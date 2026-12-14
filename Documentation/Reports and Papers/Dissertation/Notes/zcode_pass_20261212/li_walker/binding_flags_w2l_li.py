r"""Which condition fails just outside each range of the static analysis. Reads the saved tables of one run only.

    D:\Anaconda\python.exe -I binding_flags_w2l_li.py <tables folder> <results.json>

Written for the run on Li's body converted with every local coordinate kept (w2l_li.xml). Nothing here is specific to
a range: every range end comes from results.json, and the rows one grid step beyond it are read from the tables.
"""
import csv
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
T = Path(sys.argv[1])
R = json.load(open(sys.argv[2], encoding="utf-8"))
FL = lambda v: v == "True"
KO = R["reference_anat"]["knee_flex"] - R["reference"]["knee_flex_deg"]        # measured knee flexion minus the joint reading
AO = R["reference_anat"]["ankle_dorsi"] - R["reference"]["q_ankle_deg"]        # measured dorsiflexion minus the joint reading (level foot)
HFL, HEX = R["body"]["hip_flexion_allowed_deg"], R["body"]["hip_extension_allowed_deg"]
print("offsets: knee measured %.2f deg more than its reading; ankle measured %.2f deg more than its reading (level foot)" % (KO, AO))
print("hip, measured: %.2f deg of flexion allowed, %.2f deg of extension allowed" % (HFL, HEX))
print("joint readings: " + "; ".join("%s %.1f to %.1f" % (k, v[0], v[1]) for k, v in R["body"]["joint_ranges_deg"].items() if k.endswith("_L")))


def flags(r):
    return {"weight over sole": FL(r["com_over_support"]), "hip in range": FL(r["hip_in_range"]),
            "torque enough (two feet)": FL(r["dbl_all_within"]), "torque enough (one foot)": FL(r["sgl_all_within"])}


def counts(rows, fl=flags):
    c = {}
    for r in rows:
        f = [k for k, v in fl(r).items() if not v]
        c[" + ".join(f) if f else "(none fails)"] = c.get(" + ".join(f) if f else "(none fails)", 0) + 1
    return c


G = list(csv.DictReader(open(T / "T3_symmetric_postures.csv", encoding="utf-8")))
ok = [r for r in G if all(flags(r)[k] for k in ("weight over sole", "hip in range", "torque enough (two feet)"))]
up = [r for r in G if abs(float(r["trunk_pitch_deg"])) < 1e-9 and FL(r["hip_in_range"]) and FL(r["com_over_support"]) and FL(r["dbl_all_within"])]
print("\nT3: %d rows; standing on two feet %d; trunk upright and admissible %d" % (len(G), len(ok), len(up)))


def ends(name, rows, col, step, extra=lambda r: True):
    v = [float(r[col]) for r in rows]
    if not v:
        print("\n%s: no rows" % name)
        return
    lo, hi = min(v), max(v)
    print("\n%s: %.1f to %.1f (results.json: %s)" % (name, lo, hi, R.get(name + "_deg")))
    for end, sgn in ((lo, -1.0), (hi, 1.0)):
        near = [r for r in G if abs(float(r[col]) - (end + sgn * step)) <= 0.01 * step and extra(r)]
        at = [r for r in rows if abs(float(r[col]) - end) <= 0.01 * step]
        print("   at the %s end (%.1f): %d rows. One step beyond (%.1f): %d rows; failing: %s" % (
            "low" if sgn < 0 else "high", end, len(at), end + sgn * step, len(near), counts(near)))


ends("standing_trunk_pitch_range", ok, "trunk_pitch_deg", 2.5)
ends("standing_knee_flex_range", ok, "knee_flex_deg", 2.5)
ends("standing_ankle_range", ok, "q_ankle_deg", 0.5)
ends("upright_trunk_knee_range", up, "knee_flex_deg", 2.5)
ends("upright_trunk_ankle_range", up, "q_ankle_deg", 0.5)
ok1 = [r for r in G if FL(r["com_over_support"]) and FL(r["hip_in_range"]) and FL(r["sgl_all_within"])]
ends("single_sagittal_knee_range", ok1, "knee_flex_deg", 2.5)
print("\nUpright and admissible: weight ahead of the ankle %.1f to %.1f mm; measured knee flexion %.1f to %.1f; measured hip flexion %.1f to %.1f" % (
    min(float(r["com_ahead_of_ankle_m"]) for r in up) * 1000, max(float(r["com_ahead_of_ankle_m"]) for r in up) * 1000,
    min(float(r["knee_flex_deg"]) for r in up) + KO, max(float(r["knee_flex_deg"]) for r in up) + KO,
    min(float(r["hip_flex_deg"]) for r in up), max(float(r["hip_flex_deg"]) for r in up)))
print("Upright and admissible rows by knee reading and the weight range and ankle range in each:")
for k in sorted(set(float(r["knee_flex_deg"]) for r in up)):
    rs = [r for r in up if float(r["knee_flex_deg"]) == k]
    print("   knee reading %.1f: %d rows; weight %.1f to %.1f mm ahead of the ankle; ankle reading %.1f to %.1f; one-foot torque holds in %d of %d rows" % (
        k, len(rs), min(float(r["com_ahead_of_ankle_m"]) for r in rs) * 1000, max(float(r["com_ahead_of_ankle_m"]) for r in rs) * 1000,
        min(float(r["q_ankle_deg"]) for r in rs), max(float(r["q_ankle_deg"]) for r in rs), sum(1 for r in rs if FL(r["sgl_all_within"])), len(rs)))
print("Standing rows at the widest trunk pitches:")
for p in sorted(set(float(r["trunk_pitch_deg"]) for r in ok))[:1] + sorted(set(float(r["trunk_pitch_deg"]) for r in ok))[-1:]:
    rs = [r for r in ok if float(r["trunk_pitch_deg"]) == p]
    print("   trunk pitch %+.1f: knee reading %.1f to %.1f, ankle reading %.1f to %.1f, weight %.1f to %.1f mm ahead of the ankle" % (
        p, min(float(r["knee_flex_deg"]) for r in rs), max(float(r["knee_flex_deg"]) for r in rs),
        min(float(r["q_ankle_deg"]) for r in rs), max(float(r["q_ankle_deg"]) for r in rs),
        min(float(r["com_ahead_of_ankle_m"]) for r in rs) * 1000, max(float(r["com_ahead_of_ankle_m"]) for r in rs) * 1000))

# ---------------------------------------------------------------------------- one leg
S = list(csv.DictReader(open(T / "T5_single_support.csv", encoding="utf-8")))
adm = [r for r in S if FL(r["admissible"])]
ratio = lambda r: min(float(r[j + "_cap_Nm"]) / max(float(r[j + "_need_Nm"]), 1e-9) for j in ("hip", "knee", "ankle"))
tight = lambda r: min(("hip", "knee", "ankle"), key=lambda j: float(r[j + "_cap_Nm"]) / max(float(r[j + "_need_Nm"]), 1e-9))
print("\nT5 one leg: %d rows, admissible %d" % (len(S), len(adm)))
if adm:
    print("   leg inclination %.2f to %.2f deg; trunk pitch %.1f to %.1f; stance knee reading %.1f to %.1f; weight %.1f to %.1f mm ahead of the ankle; "
          "ankle reading %.1f to %.1f" % (
              min(float(r["leg_inclination_deg"]) for r in adm), max(float(r["leg_inclination_deg"]) for r in adm),
              min(float(r["trunk_pitch_deg"]) for r in adm), max(float(r["trunk_pitch_deg"]) for r in adm),
              min(float(r["stance_knee_flex_deg"]) for r in adm), max(float(r["stance_knee_flex_deg"]) for r in adm),
              min(float(r["com_ahead_of_ankle_m"]) for r in adm) * 1000, max(float(r["com_ahead_of_ankle_m"]) for r in adm) * 1000,
              min(float(r["q_ankle_deg"]) for r in adm), max(float(r["q_ankle_deg"]) for r in adm)))
    c = {}
    for r in adm:
        c[tight(r)] = c.get(tight(r), 0) + 1
    print("   tightest joint among the admissible rows: %s; smallest ratio among them %.2f; largest %.2f" % (c, min(ratio(r) for r in adm), max(ratio(r) for r in adm)))
    print("   admissible rows by stance knee reading:", {k: sum(1 for r in adm if float(r["stance_knee_flex_deg"]) == k) for k in sorted(set(float(r["stance_knee_flex_deg"]) for r in adm))})
    print("   admissible rows by trunk pitch:", {k: sum(1 for r in adm if float(r["trunk_pitch_deg"]) == k) for k in sorted(set(float(r["trunk_pitch_deg"]) for r in adm))})
c = {}
for r in S:
    if not FL(r["admissible"]):
        f = []
        if not FL(r["stance_ranges_ok"]):
            f.append("joint range")
        if not FL(r["com_over_support"]):
            f.append("weight over sole")
        if not FL(r["all_within"]):
            f.append("torque (" + tight(r) + ")")
        if float(r["swing_foot_clearance_m"]) <= 0.005:
            f.append("swing foot not clear")
        k = " + ".join(f)
        c[k] = c.get(k, 0) + 1
print("   why rows are not admissible:", c)

# ---------------------------------------------------------------------------- feet apart
P = list(csv.DictReader(open(T / "T6b_feet_apart_postures.csv", encoding="utf-8")))
P6 = R["T6"]
hold = [r["step_m"] for r in P6 if r["holds_some"]]
print("\nT6 feet apart: holds up to %.2f m; holds under every load sharing up to %s m" % (max(hold) if hold else float("nan"), max((r["step_m"] for r in P6 if r["holds_every"]), default=float("nan"))))


def why(r):
    f = []
    if not FL(r["converged"]):
        return "hip angle not solved"
    fh, rh = float(r["front_hip_flex_deg"]), float(r["rear_hip_flex_deg"])
    if fh > HFL + 1e-6:
        f.append("front hip past its flexion limit")
    if rh < -HEX - 1e-6:
        f.append("rear hip past its extension limit")
    if fh < -HEX - 1e-6:
        f.append("front hip past its extension limit")
    if rh > HFL + 1e-6:
        f.append("rear hip past its flexion limit")
    for leg in ("rear", "front"):
        k = float(r[leg + "_knee_flex_deg"]) - KO
        if k < -1e-6 or k > 60.0 + 1e-6:
            f.append(leg + " knee out of range")
        a = float(r[leg + "_ankle_dorsi_deg"]) - AO
        if a < -20.0 - 1e-6 or a > -5.0 + 1e-6:
            f.append(leg + " ankle out of range")
    return " + ".join(f) if f else "(joints in range)"


for s in sorted(set(float(r["step_m"]) for r in P)):
    rows = [r for r in P if float(r["step_m"]) == s]
    solved = [r for r in rows if FL(r["converged"])]
    inr = [r for r in solved if FL(r["ranges_ok"])]
    bal = [r for r in inr if FL(r["balanceable"])]
    hs = [r for r in solved if FL(r["holds_some"])]
    print("   %.2f m: %d rows, solved %d, joints in range %d, weight over the soles %d, holds under some sharing %d, under every sharing %d" % (
        s, len(rows), len(solved), len(inr), len(bal), len(hs), sum(1 for r in solved if FL(r["holds_every"]))))
    c = {}
    for r in solved:
        k = why(r) if not FL(r["ranges_ok"]) else ("(joints in range) weight not over the soles" if not FL(r["balanceable"]) else "(joints in range) torque short")
        k = k if not FL(r["holds_some"]) else "holds"
        c[k] = c.get(k, 0) + 1
    print("      %s" % c)
    if inr:
        print("      among the rows with joints in range: front hip %.1f to %.1f, rear hip %.1f to %.1f, trunk pitch %.1f to %.1f" % (
            min(float(r["front_hip_flex_deg"]) for r in inr), max(float(r["front_hip_flex_deg"]) for r in inr),
            min(float(r["rear_hip_flex_deg"]) for r in inr), max(float(r["rear_hip_flex_deg"]) for r in inr),
            min(float(r["trunk_pitch_deg"]) for r in inr), max(float(r["trunk_pitch_deg"]) for r in inr)))
