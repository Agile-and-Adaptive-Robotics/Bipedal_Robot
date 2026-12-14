"""Appendix D: compact headers for the ground table so its first column has room.

    D:\\Anaconda\\python.exe patch_appd_table2.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
AP = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\95-AppendixD.tex")
s = AP.read_text(encoding="utf-8")
PAIRS = [
    ("Trial & Swings R/L & Step (mm) & Travel (m) & Trunk (deg forward) & Gates failed \\", "Trial & R/L & Step & Travel & Trunk & Gates failed \\"),
    ("Swings are counted for the right and left leg, and the mean step is the distance between successive touchdowns of one foot.",
     "R/L gives the swings of the right and left leg, the step is in millimetres, the travel in metres, and the trunk angle in degrees forward; the mean step is the distance between successive touchdowns of one foot."),
]
for old, new in PAIRS:
    assert s.count(old) == 1, (s.count(old), old[:60])
    s = s.replace(old, new)
AP.write_text(s, encoding="utf-8")
print("table headers compacted")
