"""Scratch: raw joint tags of Li's file (read-only)."""
import sys, xml.etree.ElementTree as ET
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
root = ET.parse(sys.argv[1]).getroot()
for jt in root.iter("Joint"):
    if jt.findtext("Type") != "Hinge":
        continue
    n = jt.findtext("Name")
    if n not in ("hip_L", "knee_L", "ankle_L", "toe_L"):
        continue
    m = [float(x) for x in jt.findtext("LocalMatrix").split(",")]
    lp = jt.find("LocalPosition")
    rot = jt.find("Rotation")
    pos = [lp.find(a).get("Actual") for a in ("X", "Y", "Z")] if lp is not None else None
    rt = [rot.find(a).get("Actual") for a in ("X", "Y", "Z")] if rot is not None else None
    print("%-8s parent %s child %s" % (n, jt.findtext("ParentID"), jt.findtext("ChildID")))
    print("   groups of four:", [m[4 * k:4 * k + 4] for k in range(4)])
    print("   LocalPosition", pos, " Rotation", rot, " limits", jt.find("LowerLimit").find("LimitPos").get("Actual"), jt.find("UpperLimit").find("LimitPos").get("Actual"))
