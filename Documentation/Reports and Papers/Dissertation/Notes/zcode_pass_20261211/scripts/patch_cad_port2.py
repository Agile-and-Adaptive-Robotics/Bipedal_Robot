"""Section 6.3.3: remove the repeated naming of the Rybak model and spell out both layer names.

    D:\\Anaconda\\python.exe patch_cad_port2.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\60-sns.tex")
s = P.read_text(encoding="utf-8")
old = ("The rebuilt two-level model of \\citet{rybak_modelling_2006} reproduced the same two responses: stimulation at the PF level deleted a flexor burst while later bursts stayed on schedule, "
       "and stimulation at the RG level shifted them (Appendix~\\ref{sec:rybak_verification}).")
new = ("In that model, stimulation at the pattern-formation level deleted a flexor burst while the later bursts stayed on schedule, "
       "and stimulation at the rhythm-generator level shifted them (Appendix~\\ref{sec:rybak_verification}).")
assert s.count(old) == 1, s.count(old)
P.write_text(s.replace(old, new), encoding="utf-8")
print("6.3.3 second sentence fixed")
