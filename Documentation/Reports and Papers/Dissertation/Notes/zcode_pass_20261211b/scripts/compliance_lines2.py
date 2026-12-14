"""Final file:line evidence for the check file of the 11 December second pass (read-only).

    D:\\Anaconda\\python.exe -I compliance_lines2.py
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
REPO = Path(r"D:\GitHub\Bipedal_Robot")
DR = REPO / "Documentation" / "Reports and Papers" / "Dissertation" / "Draft_ZCode_20261203"
CH = DR / "chapters"
cache = {}


def lines(name):
    if name not in cache:
        cache[name] = (DR / name).read_bytes().decode("utf-8-sig").replace("\r\n", "\n").split("\n")
    return cache[name]


def at(name, *anchors):
    for anchor in anchors:
        hits = [n for n, l in enumerate(lines(name), 1) if anchor in l]
        print("%-20s %-8s %s" % (name.replace("chapters/", ""), ",".join(map(str, hits[:6])) or "NOT FOUND", anchor[:78]))


at("chapters/15-background.tex", "robot2327")
at("chapters/30-torque.tex", "robot2327", "robot2372", "fraction of the evaluated joint range")
at("chapters/60-sns.tex", "(Section~\\ref{sec:app_lumbar_rhythm})", "Appendix~\\ref{sec:app_biw2lvar_ground}", "Appendix~\\ref{sec:app_biw2l_torso}")
at("chapters/70-overall.tex", "by evaluating the torque each route delivers")
at("chapters/94-AppendixC.tex", "\\section{Robot2327:", "robot2327", "robot2372", "portion of the evaluated range", "bend-radius tests", "collinearity test")
at("chapters/95-AppendixD.tex", "SNS-Simscape replicates", "Upward assistance from the virtual harness", "channel-cycle tests", "are evaluated separately", "Higher recruitment could therefore")
print()
names = ("CAD robot", "CAD model", "CAD linkage", "robot counterpart", "Gait2392 robot", "senses on", "senses off",
         "44 developed", "44 of 54", "trapezoidal estimates", "framework allows", "AARL robot (CAD)", "selected connections")
for f in sorted(CH.glob("*.tex")):
    L = lines("chapters/" + f.name)
    left = [(a, [n for n, l in enumerate(L, 1) if a in l][:4]) for a in names if any(a in l for l in L)]
    if left:
        print("left in %-18s %s" % (f.name, left))
print()
for f in sorted(CH.glob("*.tex")):
    L = lines("chapters/" + f.name)
    a = sum(len(re.findall(r"\brobot23(?:27|72)\b", l)) for l in L)
    b = sum(l.count("AARL biped") for l in L)
    if a or b:
        print("%-18s robot2327/robot2372: %d | AARL biped: %d" % (f.name, a, b))
print()
for f in sorted(CH.glob("*.tex")):
    L = lines("chapters/" + f.name)
    hits = [(n, m.group(0)) for n, l in enumerate(L, 1) for m in re.finditer(r"\b[Ss]elected\b", l)]
    if hits:
        print("%-18s 'selected' at lines %s" % (f.name, [n for n, _ in hits][:14]))
print()
L = lines("chapters/95-AppendixD.tex")
print("longtable in Appendix D at line", [n for n, l in enumerate(L, 1) if "\\begin{longtable}" in l])
L = lines("chapters/60-sns.tex")
print("Chapter 6 lines:", len(L), "| Appendix D lines:", len(lines("chapters/95-AppendixD.tex")))
