"""Muscle settings and body of every walker project file that descends from Li's project, each against Li's own file.

    D:\\Anaconda\\envs\\myo\\python.exe -I aproj_family.py
Read only. Uses the port's own parser (imported by path; its main() is not called).
"""
import importlib.util
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
REPO = Path(r"D:\GitHub\Bipedal_Robot")
NM = REPO / "Neuromechanical_Models"
MK = REPO / r"Code\MuJoCo_SNS\spinal\w2l_mujoco\make_w2l_mjcf.py"
FILES = [
    ("Li, 2023-12-19", NM / "Li Model" / "walk tester rearranged.aproj"),
    ("Walker_2_Layer_CPG, 2026-09-16", NM / "Walker_2_Layer_CPG" / "Walker_2_Layer_CPG.aproj"),
    ("BilateralRG backup_v0, 2026-09-22", NM / "Walker_2_Layer_CPG_BilateralRG" / "tools" / "backup_v0" / "Walker_2_Layer_CPG_BilateralRG.aproj"),
    ("BilateralRG backup_v1, 2026-09-22", NM / "Walker_2_Layer_CPG_BilateralRG" / "tools" / "backup_v1_bilateralRG" / "Walker_2_Layer_CPG_BilateralRG.aproj"),
    ("BilateralRG backup_v2, 2026-09-22", NM / "Walker_2_Layer_CPG_BilateralRG" / "tools" / "backup_v2_commissural" / "Walker_2_Layer_CPG_BilateralRG.aproj"),
    ("BilateralRG backup_v5, 2026-09-22", NM / "Walker_2_Layer_CPG_BilateralRG" / "tools" / "backup_v5_prefix_20261002" / "Walker_2_Layer_CPG_BilateralRG.aproj"),
    ("BilateralRG, 2026-10-18", NM / "Walker_2_Layer_CPG_BilateralRG" / "Walker_2_Layer_CPG_BilateralRG.aproj"),
    ("BilateralRG tuned, 2026-10-20", NM / "Walker_2_Layer_CPG_BilateralRG" / "Walker_2_Layer_CPG_BilateralRG_tuned20261020.aproj"),
    ("V2 winner, 2026-10-16", REPO / r"Code\MuJoCo_SNS\spinal\reports_20261016\w2l_animatlab\V2" / "Walker_2_Layer_CPG_BilateralRG_V2_winner.aproj"),
    ("W2L_Treadmill_FrozenRoot, 2026-10-30", NM / "W2L_Treadmill_FrozenRoot" / "W2L_Treadmill_FrozenRoot.aproj"),
    ("W2L_Geometry, 2026-10-31", NM / "W2L_Geometry_20261031" / "W2L_Geometry.aproj"),
    ("W2L_VirtualWalker, 2026-10-31", NM / "W2L_VirtualWalker_20261031" / "W2L_VirtualWalker.aproj"),
    ("W2L_VirtualWalker_Newer, 2026-10-31", NM / "W2L_VirtualWalker_Newer_20261031" / "W2L_VirtualWalker_Newer.aproj"),
]
spec = importlib.util.spec_from_file_location("mk", str(MK))
mk = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mk)


def snap(path):
    m = mk.parse_aproj(str(path))
    att = m["attachments"]
    out = {"mass": {}, "joints": {}, "muscles": {}, "nbodies": len(m["bodies"]), "nattach": len(att)}
    for b in m["bodies"]:
        out["mass"][b.name] = (b.type, round(b.mass_kg, 6), tuple(round(x, 6) for x in b.lwh) if b.type == "Box" else None,
                               bool(b.freeze), None if b.joint is None else (b.joint["lower_deg"], b.joint["upper_deg"]))
    for mu in m["muscles"]:
        out["muscles"][mu["name"]] = {
            "path": tuple(sorted(att[a].name if a in att else "?" for a in mu["attach_ids"])),
            "b": mu["st_b"], "max": mu["max_tension"], "kse": mu["kse"], "kpe": mu["kpe"], "B": mu["B"],
            "L0": mu["resting_length"], "Lw": mu["lwidth"], "a": mu["st_a"], "c": mu["st_c"], "d": mu["st_d"]}
    return out


S = []
for label, p in FILES:
    if not p.exists():
        print("MISSING", label, p)
        continue
    s = snap(p)
    s["label"], s["file"] = label, p.name
    S.append(s)
li = S[0]
print("Li: bodies %d, attachments %d, muscles %d" % (li["nbodies"], li["nattach"], len(li["muscles"])))
print("Li body names:", sorted(li["mass"]))
for s in S:
    bodies_same = {k for k in li["mass"] if k in s["mass"] and li["mass"][k] == s["mass"][k]}
    changed = sorted(k for k in li["mass"] if k in s["mass"] and li["mass"][k] != s["mass"][k])
    missing = sorted(set(li["mass"]) - set(s["mass"]))
    added = sorted(set(s["mass"]) - set(li["mass"]))
    print("\n== %s  (%s)" % (s["label"], s["file"]))
    print("   bodies %d, attachments %d, muscles %d; Li's bodies unchanged %d of %d; changed %s; missing %s; added %d (%s)" % (
        s["nbodies"], s["nattach"], len(s["muscles"]), len(bodies_same), len(li["mass"]), changed, missing, len(added), added[:6]))
    for k in changed:
        print("      changed body %s: Li %s -> here %s" % (k, li["mass"][k], s["mass"][k]))
    li_by_path = {v["path"]: (n, v) for n, v in li["muscles"].items()}
    same, diff, nop = 0, [], []
    for n, v in s["muscles"].items():
        if v["path"] not in li_by_path:
            nop.append((n, v["path"]))
            continue
        n0, v0 = li_by_path[v["path"]]
        d = ["%s %g->%g" % (k, v0[k], v[k]) for k in ("b", "max", "kse", "kpe", "B", "L0", "Lw", "a", "c", "d") if abs(v0[k] - v[k]) > 1e-9 * max(1.0, abs(v0[k]))]
        if d:
            diff.append("%s (Li name %s): %s" % (n, n0, "; ".join(d)))
        else:
            same += 1
    print("   muscles on Li's attachment paths: unchanged %d, changed %d, not on a Li path %d" % (same, len(diff), len(nop)))
    for d in diff:
        print("      " + d)
    for n, pth in nop:
        print("      not in Li: %s on %s" % (n, pth))
