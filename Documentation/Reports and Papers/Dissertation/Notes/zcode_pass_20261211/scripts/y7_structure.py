"""Compare section structure of Codex Y7 chapters with the merged chapters.

    D:\\Anaconda\\python.exe y7_structure.py
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
MY = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters")
Y7 = Path(r"C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec11_Dissertation_Y7\Source\chapters")
HEAD = re.compile(r"\\(sub)*section\{([^}]*)\}")
for name in sys.argv[1:]:
    a = MY.joinpath(name).read_text(encoding="utf-8").splitlines()
    b = Y7.joinpath(name).read_text(encoding="utf-8").splitlines()
    print(f"===== {name}: merged {len(a)} lines | Y7 {len(b)} lines")
    ha = [(i + 1, m.group(2)) for i, x in enumerate(a) for m in [HEAD.search(x)] if m]
    hb = [(i + 1, m.group(2)) for i, x in enumerate(b) for m in [HEAD.search(x)] if m]
    ta = {t for _, t in ha}
    tb = {t for _, t in hb}
    print("-- headings in Y7 but not in merged:")
    for n, t in hb:
        if t not in ta:
            print(f"   Y7:{n}  {t}")
    print("-- headings in merged but not in Y7:")
    for n, t in ha:
        if t not in tb:
            print(f"   MY:{n}  {t}")
    # figures and tables
    for kind in ("fig", "tab"):
        la = {m.group(1) for x in a for m in re.finditer(r"\\label\{" + kind + r":([^}]*)\}", x)}
        lb = {m.group(1) for x in b for m in re.finditer(r"\\label\{" + kind + r":([^}]*)\}", x)}
        print(f"-- {kind} labels in Y7 not in merged: {sorted(lb - la)}")
        print(f"-- {kind} labels in merged not in Y7: {sorted(la - lb)}")
