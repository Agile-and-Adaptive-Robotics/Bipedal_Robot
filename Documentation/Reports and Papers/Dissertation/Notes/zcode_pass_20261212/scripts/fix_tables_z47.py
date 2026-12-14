"""Tighten two of the new result tables (pulse response and pathway interventions).

    D:\\Anaconda\\python.exe -I fix_tables_z47.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\97-AppendixF.tex")
t = P.read_bytes().decode("utf-8")
EDITS = [
    # pulse response table
    (r"Pulse at & Phase of the PF & PF voltage & Iliacus MN voltage & Later RG-F voltage \\",
     r"Pulse at & Phase & PF & Iliacus MN & Later RG-F \\"),
    (r"Each entry is the largest departure from the matched baseline in the response window.}",
     r"Each entry is the largest departure from the matched baseline in the response window, in millivolts. The phase is that of the hip-flexor PF.}"),
    # pathway interventions table
    (r"\begin{tabularx}{\textwidth}{@{}X r r c r > {\raggedright\arraybackslash}p{0.20\textwidth}@{}}",
     r"\setlength{\tabcolsep}{4pt}\begin{tabularx}{\textwidth}{@{}>{\hsize=1.25\hsize\linewidth=\hsize}X r r c r >{\hsize=0.75\hsize\linewidth=\hsize\raggedright\arraybackslash}X@{}}"),
    (r"Intervention & Left strikes & Right strikes & Median phase & Displacement (\unit{\meter}) & Criterion \\",
     r"Intervention & Left & Right & Median phase & Displacement & Criterion \\"),
    (r"Strikes were counted over $4.5\leq t<30$\,s.}",
     r"Strikes were counted over $4.5\leq t<30$\,s and are listed for the left and right feet; displacement is in meters.}"),
]
for old, new in EDITS:
    assert t.count(old) == 1, (t.count(old), old[:70])
    t = t.replace(old, new)
P.write_bytes(t.encode("utf-8"))
print("written", len(EDITS), "edits")
