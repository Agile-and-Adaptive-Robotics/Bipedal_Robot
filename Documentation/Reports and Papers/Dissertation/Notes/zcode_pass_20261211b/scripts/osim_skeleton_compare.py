"""Compare the master's-era robot model with the generic Gait2392 file: segment masses and joint locations (read-only).

    D:\\Anaconda\\python.exe -I osim_skeleton_compare.py
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
OSIM = Path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody")


def body(t, name):
    m = re.search(r"<Body name=\"%s\">(.*?)</Body>" % re.escape(name), t, flags=re.S)
    return m.group(1) if m else ""


def joint(t, name):
    m = re.search(r"<[A-Za-z]+Joint name=\"%s\">(.*?)</[A-Za-z]+Joint>" % re.escape(name), t, flags=re.S)
    return m.group(1) if m else ""


files = ["ConnorBipedal.osim", "gait2327.osim", "gait2392_simbody.osim", "gait2392_robotbody.osim"]
T = {f: (OSIM / f).read_text(encoding="utf-8", errors="replace") for f in files}
for b in ("femur_r", "tibia_r", "pelvis"):
    print("mass of %-8s" % b, {f: (re.search(r"<mass>([^<]+)</mass>", body(T[f], b)) or [None, "?"])[1] for f in files})
for j in ("hip_r", "knee_r", "ankle_r"):
    print("location of %-7s" % j, {f: (re.search(r"<location>([^<]+)</location>", joint(T[f], j)) or [None, "?"])[1].strip() for f in files})
print("joint names:", re.findall(r"<[A-Za-z]+Joint name=\"([^\"]+)\"", T["ConnorBipedal.osim"]))
for f in files:
    right = re.findall(r"<Thelen2003Muscle name=\"([^\"]+)\"", T[f])
    disabled = len(re.findall(r"<Thelen2003Muscle name=\"[^\"]*_(?:r|l)\">(?:(?!</Thelen2003Muscle>).)*?<appliesForce>false</appliesForce>", T[f], flags=re.S))
    print("%-26s muscles named *_r: %d | *_l: %d | entries with appliesForce false: %d" % (f, sum(n.endswith("_r") for n in right), sum(n.endswith("_l") for n in right), disabled))
print("any 'weld' or 'CustomJoint' in ConnorBipedal.osim:", bool(re.search(r"<WeldJoint|<CustomJoint|EllipsoidJoint", T["ConnorBipedal.osim"])))
print("any body named like a robot link (link, thigh, shank, AH):", [b for b in re.findall(r"<Body name=\"([^\"]+)\"", T["ConnorBipedal.osim"])])
