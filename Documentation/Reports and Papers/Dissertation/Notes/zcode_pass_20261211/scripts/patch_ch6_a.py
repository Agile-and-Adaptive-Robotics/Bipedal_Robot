"""Four wording edits in the combined Chapter 6. Each replacement must match exactly once.

    D:\\Anaconda\\python.exe patch_ch6_a.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\60-sns.tex")
BEFORE = Path(r"D:\GitHub\Bipedal_Robot\.zcode\diss_merge_20261211\60-sns.merged.tex")
raw = P.read_bytes()
if not BEFORE.exists():
    BEFORE.write_bytes(raw)
s = raw.decode("utf-8")
EDITS = [
    ("through one block, named MuJoCo Plant in its library. The block loads",
     "through one block. The block loads"),
    ("The pulse increased force in the vastus medialis, at first reduced force in the short head of biceps femoris, and extended the knee by \\ang{0.94} relative to the unstimulated trial (Figure~\\ref{fig:sns_reflex_current}). Disconnecting the sensory pathways abolished the response.",
     "The pulse increased force in the vastus medialis and at first reduced force in the short head of biceps femoris. The knee extended by \\ang{0.94} relative to the unstimulated trial (Figure~\\ref{fig:sns_reflex_current}). Disconnecting the sensory pathways abolished the response."),
    ("so the biceps pressure command rose and the triceps command fell. With \\qty{0.625}{\\kilogram} in the cup, the arm had descended \\ang{2.00} with feedback and \\ang{7.85} with the same pathways disabled (Figure~\\ref{fig:sns_beverage_current}).",
     "The biceps pressure command rose and the triceps command fell. With \\qty{0.625}{\\kilogram} in the cup, the arm had descended \\ang{2.00} with feedback and \\ang{7.85} with the same pathways disabled (Figure~\\ref{fig:sns_beverage_current}). "
     "Together, the two models show how the same graphical tools can excite one muscle and inhibit its antagonist at the knee, or adjust pressure in opposing artificial muscles to resist a load at the elbow. Appendix~\\ref{sec:spiking_results} compares the arm response with a spiking neural model."),
    ("\n\nTogether, the two models show how the same graphical tools can excite one muscle and inhibit its antagonist at the knee, or adjust pressure in opposing artificial muscles to resist a load at the elbow. Appendix~\\ref{sec:spiking_results} compares the arm response with a spiking neural model.\n",
     "\n"),
    ("four speeds \\citep{hamner_muscle_2013}, ten predictive",
     "four speeds, ten predictive"),
]
for old, new in EDITS:
    n = s.count(old)
    assert n == 1, (n, old[:60])
    s = s.replace(old, new)
P.write_bytes(s.encode("utf-8"))
print("5 edits applied; copy of the merged chapter as delivered kept at", BEFORE)
