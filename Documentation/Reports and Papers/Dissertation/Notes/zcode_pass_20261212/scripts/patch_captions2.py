"""Trim two captions by one line.

    D:\\Anaconda\\python.exe -I patch_captions2.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\97-AppendixF.tex")
t = P.read_bytes().decode("utf-8")
EDITS = [
    ("\\textbf{(C)} Lumbar bending pattern cells. \\textbf{(D)} Lumbar rotation pattern cells. \\textbf{(E)} Erector spinae motor neurons. \\textbf{(F)} Internal oblique motor neurons. \\textbf{(G)} Vastus lateralis (solid) and semimembranosus (dashed) activation. \\textbf{(H)} Knee bend of both legs. \\textbf{(I)} Vertical foot force under each foot.",
     "\\textbf{(C)} Lumbar bending and \\textbf{(D)} rotation pattern cells. \\textbf{(E)} Erector spinae and \\textbf{(F)} internal oblique motor neurons. \\textbf{(G)} Vastus lateralis (solid) and semimembranosus (dashed). \\textbf{(H)} Knee bend. \\textbf{(I)} Foot force."),
    ("Rhythm-generator voltage, joint angles, heel forces, and travel of the W2L model for the intact trial and four interventions of Table~\\ref{tab:app_w2l_deletions}. \\textbf{(A)} Rhythm-generator voltage. \\textbf{(B)} Hip flexion. \\textbf{(C)} Knee flexion. \\textbf{(D)} Heel force, \\qtyrange{12}{18}{\\second}. \\textbf{(E)} Heel force, \\qtyrange{4}{30}{\\second}. \\textbf{(F)} Travel of the body from its position at \\qty{4.5}{\\second}. Blue solid: left leg. Orange dashed: right leg. Ticks: counted heel strikes.",
     "Rhythm, joints, forces, and travel of the W2L model for the intact trial and four interventions of Table~\\ref{tab:app_w2l_deletions}. \\textbf{(A)} Rhythm-generator voltage. \\textbf{(B)} Hip flexion. \\textbf{(C)} Knee flexion. \\textbf{(D)} and \\textbf{(E)} Heel force, \\qtyrange{12}{18}{\\second} and \\qtyrange{4}{30}{\\second}. \\textbf{(F)} Travel from \\qty{4.5}{\\second}. Blue: left leg. Orange: right leg. Ticks: counted heel strikes."),
]
for old, new in EDITS:
    assert t.count(old) == 1, (t.count(old), old[:60])
    t = t.replace(old, new)
P.write_bytes(t.encode("utf-8"))
print("patched")
