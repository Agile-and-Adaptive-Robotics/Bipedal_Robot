"""Appendix D: "selected" replaced where the meaning is an optimized design, a returned result, or a choice.

    D:\\Anaconda\\python.exe patch_appd_words.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\95-AppendixD.tex")
s = P.read_text(encoding="utf-8")
PAIRS = [
    ("selected keyframe 0 on reset", "chose keyframe 0 on reset"),
    ("groups the selected incoming connections", "groups the chosen incoming connections"),
    ("factorization selected six", "factorization returned six"),
    ("baseline and selected actuator designs", "baseline and optimized actuator designs"),
    ("The selected design used three", "The optimized design used three"),
    ("curve for the selected \\qty{40}{\\milli\\meter} BPAs", "curve for the optimized \\qty{40}{\\milli\\meter} BPAs"),
    ("The selected design gave", "The optimized design gave"),
    ("With baseline and selected actuators", "With baseline and optimized actuators"),
    ("for the selected design", "for the optimized design"),
    ("one selected-design trial", "one trial of the optimized design"),
    ("The currents were selected to isolate", "The currents were chosen to isolate"),
    ("the selected controller better matched", "the optimized controller better matched"),
    ("speed selected a tumbling trajectory", "speed returned a tumbling trajectory"),
    ("At the same selected parameters", "At the same parameters"),
    ("used the same selected parameters", "used the same parameters"),
    ("rerun a selected experiment", "rerun a chosen experiment"),
    ("plot selected intervals", "plot chosen intervals"),
    ("its selected design one", "its optimized design one"),
]
for old, new in PAIRS:
    n = s.count(old)
    print(f"{n} x {old[:60]}")
    s = s.replace(old, new)
P.write_text(s, encoding="utf-8")
import re
left = [(m.start(), s[max(0, m.start() - 70):m.start() + 50].replace("\n", " ")) for m in re.finditer(r"(?i)\bselected\b", s)]
print("remaining:", len(left))
for _, ctx in left:
    print("  ", ctx)
