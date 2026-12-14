"""Final-state scans for the 11 December pass (read-only).

    D:\\Anaconda\\python.exe -I final_scan.py
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
CH = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters")
files = sorted(CH.glob("*.tex"))
T = {f.name: f.read_bytes().decode("utf-8-sig").replace("\r\n", "\n") for f in files}


def ln(name, pos):
    return T[name].count("\n", 0, pos) + 1


print("=== 1. tables that can break across pages (longtable)")
for n, t in T.items():
    for m in re.finditer(r"\\begin\{longtable\}", t):
        seg = t[m.start(): m.start() + 400]
        rows = t[m.start(): t.find("\\end{longtable}", m.start())].count("\\\\")
        print("  %-18s:%-4d rows about %d" % (n, ln(n, m.start()), rows))

print("\n=== 2. first mentions of 'harness' in Appendix D, with the section they fall in")
t = T["95-AppendixD.tex"]
secs = [(m.start(), re.sub(r"\\label\{[^}]*\}", "", m.group(0))[:70]) for m in re.finditer(r"^\\(?:sub)*section\{[^}]*\}", t, flags=re.M)]
shown = 0
for m in re.finditer(r"harness", t):
    s = [x for x in secs if x[0] < m.start()]
    if shown < 9:
        print("  :%-4d in [%s]  ...%s..." % (ln("95-AppendixD.tex", m.start()), s[-1][1] if s else "intro", t[max(0, m.start() - 60): m.start() + 50].replace("\n", " ")))
    shown += 1
print("  total mentions:", shown)

print("\n=== 3. flagged words in the edited chapters (for the report; not changed)")
rx = re.compile(r"\b(selected|checks?|checked|checking|hold[- ]?outs?|landings?|we|our|ours|sleeve|trapezoidal|deletion\w*)\b", re.I)
for n in ("60-sns.tex", "70-overall.tex", "80-conclusion.tex", "95-AppendixD.tex", "92-AppendixA.tex", "94-AppendixC.tex"):
    for m in rx.finditer(T[n]):
        ctx = T[n][max(0, m.start() - 45): m.end() + 45].replace("\n", " ")
        print("  %-16s:%-4d %-12s ...%s..." % (n, ln(n, m.start()), m.group(0).lower(), ctx))

print("\n=== 4. passages that name the robot model in Background, Chapter 4, Appendix C (candidates for robot2327 / robot2372)")
want = {"15-background.tex": (114, 130, 134, 149), "94-AppendixC.tex": (440, 442, 444, 446), "30-torque.tex": (777,), "10-introduction.tex": (22,)}
for n, nums in want.items():
    L = T[n].split("\n")
    for k in nums:
        line = L[k - 1] if k <= len(L) else ""
        for m in re.finditer(r"robot[- ](?:leg )?model|robot model|expanded design|master's robot|27 muscl\w+|rerouted", line):
            print("  %-16s:%-4d ...%s..." % (n, k, line[max(0, m.start() - 130): m.end() + 110]))
            break

print("\n=== 5. sentences to reword")
for n, key in (("95-AppendixD.tex", "as closely as the block framework allows"),):
    for m in re.finditer(re.escape(key), T[n]):
        print("  %s:%d ...%s..." % (n, ln(n, m.start()), T[n][max(0, m.start() - 160): m.end() + 60]))
