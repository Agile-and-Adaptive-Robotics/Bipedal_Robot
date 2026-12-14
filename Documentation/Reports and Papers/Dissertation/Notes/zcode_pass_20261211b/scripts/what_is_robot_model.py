"""What is the master's-era 'robot model' built on? Read-only evidence check.

    D:\\Anaconda\\python.exe -I what_is_robot_model.py
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
REPO = Path(r"D:\GitHub\Bipedal_Robot")
DISS = REPO / "Documentation" / "Reports and Papers" / "Dissertation"
CH = DISS / "Draft_ZCode_20261203" / "chapters"
OSIM = REPO / "Solid_Models" / "OpenSim" / "Gait2392_Robotbody"

print("=== 1. Background section, lines 100-112 and 136-150")
L = (CH / "15-background.tex").read_bytes().decode("utf-8-sig").replace("\r\n", "\n").split("\n")
for k in list(range(100, 106)) + list(range(114, 115)) + list(range(134, 151)):
    if L[k - 1].strip():
        print("%d| %s" % (k, L[k - 1][:900]))

print("\n=== 2. bibliography entries")
bib = (DISS / "Draft_ZCode_20261203" / "thesis.bib").read_bytes().decode("utf-8", errors="replace")
for key in ("bolen_bipedal_2019", "bolen_determination_2019", "morrow_optimization_2020"):
    i = bib.find("{%s," % key)
    j = bib.find("\n@", i)
    print(re.sub(r"\s+", " ", bib[bib.rfind("@", 0, i): j])[:520])

print("\n=== 3. OpenSim model files in Solid_Models/OpenSim/Gait2392_Robotbody")
for f in sorted(OSIM.glob("*.osim")):
    t = f.read_text(encoding="utf-8", errors="replace")
    bodies = re.findall(r"<Body name=\"([^\"]+)\"", t)
    joints = re.findall(r"<([A-Za-z]+Joint) name=\"([^\"]+)\"", t)
    muscles = re.findall(r"<Thelen2003Muscle name=\"([^\"]+)\"", t)
    print("%-38s %7d bytes | bodies %d | joints %d | Thelen muscles %d" % (f.name, f.stat().st_size, len(bodies), len(joints), len(muscles)))
    print("      first bodies:", bodies[:9])
    print("      knee/hip joints:", [n for kind, n in joints if re.search(r" knee| hip|ankle", n)][:8])

print("\n=== 4. figure alt text for the Background figures")
for stem in ("aarl_opensim_comparison", "masters_routing_and_arms", "masters_torque_comparison"):
    for d in (DISS / "Figures" / "15-background", DISS / "Figures" / "30-torque", DISS / "Figures" / "Components"):
        for p in d.rglob(stem + ".*"):
            if p.suffix == ".alt.txt":
                print("%s:\n   %s" % (p.name, p.read_text(encoding="utf-8", errors="replace")[:700]))
Lc = (CH / "15-background.tex").read_bytes().decode("utf-8-sig").replace("\r\n", "\n")
for stem in ("aarl_opensim_comparison", "masters_routing_and_arms", "masters_torque_comparison"):
    for m in re.finditer(r"\\includegraphics\[[^\]]*\]\{([^}]*%s[^}]*)\}" % stem, Lc):
        print("   included file:", m.group(1))

print("\n=== 5. where the dissertation says the master's model relates to Gait2392")
for name in ("15-background.tex", "10-introduction.tex", "30-torque.tex", "94-AppendixC.tex", "60-sns.tex"):
    T = (CH / name).read_bytes().decode("utf-8-sig").replace("\r\n", "\n")
    for m in re.finditer(r"[^.]*(robot-body|robotbody|Robotbody|master's model|master's robot|robot leg model|robot-leg model|Gait2392_Robotbody)[^.]*\.", T):
        print("  %-18s:%-4d %s" % (name, T.count("\n", 0, m.start()) + 1, m.group(0).strip()[:330]))
