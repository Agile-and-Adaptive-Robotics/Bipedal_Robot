"""Chapter 6: the CAD results opening keeps only the ideal-tension trial; the pneumatic trials follow in the ported paragraphs.

    D:\\Anaconda\\python.exe patch_ch6_cad.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\60-sns.tex")
s = P.read_text(encoding="utf-8")
old = (" The pneumatic trial then required the same movement with BPAs. The pressure-driven CAD robot completed the same sequence of seven right and six left swings as the model with ideal tensile actuators (Figure~\\ref{fig:cad_bpa_comparison})."
       " In both \\qty{28}{\\second} simulations, the feet changed support twelve times during the final \\qty{12}{\\second}. The pelvic harness supplied \\qty{77.5}{\\percent} of body weight during that interval and guided the position and orientation of the pelvis."
       " With pneumatic actuation, the mean right and left foot loads were \\qty{79.3}{\\newton} and \\qty{86.4}{\\newton}, respectively. The robot stepped in place with \\qty{7.3}{\\centi\\meter} of backward pelvic drift."
       " Rotation of the torso relative to the pelvis reached \\ang{1.04} during scoring and \\ang{1.38} over the full trial.")
assert s.count(old) == 1, s.count(old)
new = " The pneumatic trials then required the same alternation with BPAs, first through the Simulink interface and then in MuJoCo with a test of where the foot comes down (Figure~\\ref{fig:cad_bpa_comparison})."
s = s.replace(old, new)
P.write_text(s, encoding="utf-8")
a = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\95-AppendixD.tex").read_text(encoding="utf-8")
print("Appendix D carries the moved values:", {k: (k in a) for k in ("79.3", "86.4", "7.3}{\\centi\\meter}", "1.04}", "1.38}")})
