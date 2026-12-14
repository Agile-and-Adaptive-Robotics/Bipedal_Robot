"""Appendix D layout fixes for the combined-controller section: figure captions, two table layouts, one row label.

    D:\\Anaconda\\python.exe patch_appd_layout.py
"""
import shutil
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
AP = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\95-AppendixD.tex")
FIG = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Figures\95-AppendixD")
RES = Path(r"D:\temp\queue_20261211\results")
s = AP.read_text(encoding="utf-8")
PAIRS = [
    ("\\textbf{(D)} to \\textbf{(I)} Mean command to the hip flexor, hip extensor, knee extensor, knee flexor, ankle plantarflexor, and ankle dorsiflexor motor neurons.",
     "\\textbf{(D)} to \\textbf{(G)} Mean command to the hip flexor, hip extensor, knee extensor, and knee flexor motor neurons."),
    ("X *{5}{>{\\raggedright\\arraybackslash}p{2.35cm}}@{}}", "X *{5}{>{\\raggedright\\arraybackslash}p{2.15cm}}@{}}"),
    ("\\label{tab:app_combined_ground}\n\\begin{tabularx}{\\textwidth}{@{}>{\\raggedright\\arraybackslash}Xrrrr>{\\raggedright\\arraybackslash}p{3.4cm}@{}}",
     "\\label{tab:app_combined_ground}\n\\setlength{\\tabcolsep}{4pt}\n\\begin{tabularx}{\\textwidth}{@{}>{\\raggedright\\arraybackslash}Xrrrr>{\\raggedright\\arraybackslash}p{3.2cm}@{}}"),
    ("Tether at \\qty{500}{\\newton\\per\\meter} and \\qty{20}{\\newton\\per\\meter\\per\\second} & 5/4",
     "Fore-aft tether: spring \\qty{500}{\\newton\\per\\meter}, damper \\qty{20}{\\newton\\per\\meter\\per\\second} & 5/4"),
]
for old, new in PAIRS:
    assert s.count(old) == 1, (s.count(old), old[:70])
    s = s.replace(old, new)
AP.write_text(s, encoding="utf-8")
for stem in ("neural_air", "neural_ground"):
    for ext in (".pdf", ".png"):
        shutil.copyfile(RES / ("app7_" + stem + ext), FIG / ("app_combined_" + stem + ext))
(FIG / "app_combined_neural_air.alt.txt").write_text("Alt text: Seven rows of traces over four seconds, two columns: every sensory synapse disconnected (left) and sensory synapses at the strengths found in air (right). Rhythm cells alternate in both columns with a plateau near 6 millivolts. Pattern cells of the hip and knee alternate; with sensory input on the bursts are shorter and the knee pattern cells overlap more. The commands to four motor layers follow the pattern cells.\n", encoding="utf-8")
(FIG / "app_combined_neural_ground.alt.txt").write_text("Alt text: The same seven rows on the ground with the trunk held. The traces in the two columns are nearly the same: sensory input changes the rhythm and pattern bursts little on the ground.\n", encoding="utf-8")
print("layout fixes applied")
