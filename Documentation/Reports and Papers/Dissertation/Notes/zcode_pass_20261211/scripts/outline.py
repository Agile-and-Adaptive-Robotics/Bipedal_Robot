"""Outline a chapter file from a start line: headings, floats, and paragraph heads.

    D:\\Anaconda\\python.exe -I outline.py <chapter file> <start line> [head chars]
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
path, start = Path(sys.argv[1]), int(sys.argv[2])
head = int(sys.argv[3]) if len(sys.argv) > 3 else 135
lines = path.read_text(encoding="utf-8").splitlines()
FLOATPART = ("\\begin", "\\end", "\\centering", "\\includegraphics", "\\toprule", "\\midrule", "\\bottomrule", "\\caption", "\\label", "\\setlength", "\\value", "\\addtocontents", "\\FloatBarrier", "\\Needspace", "\\small", "\\footnotesize", "\\resizebox", "\\begin", "\\toprule", "\\hline")
for i, x in enumerate(lines, 1):
    if i < start:
        continue
    s = x.strip()
    if not s:
        continue
    if s.startswith("\\subsection") or s.startswith("\\section") or s.startswith("\\subsubsection") or s.startswith("\\paragraph"):
        print(f"{i}: HEAD {s[:150]}")
    elif s.startswith(FLOATPART):
        print(f"{i}:    float-part {s[:110]}")
    elif s.endswith("\\\\"):
        print(f"{i}:    table-row {s[:80]}")
    else:
        print(f"{i}: P ({len(s)}) {s[:head]}")
