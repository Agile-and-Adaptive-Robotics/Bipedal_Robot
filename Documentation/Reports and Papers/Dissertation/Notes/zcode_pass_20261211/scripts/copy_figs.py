"""Copy the three combined-controller figures and their alt text into the Appendix D figure folder.

    D:\\Anaconda\\python.exe copy_figs.py
"""
import shutil
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
RES = Path(r"D:\temp\queue_20261211\results")
FIG = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Figures\95-AppendixD")
ALT = {
    "app_combined_overlay": "Five columns of hip angle (top row) and knee bend (bottom row) over one cycle. A black curve is the human walking reference. Model curves: in air with sensory input cut the hip and knee swing widely; in air with sensory input on the knee follows the human curve and peaks at 71 percent of the cycle; on the ground, with sensory input cut or on and with the lift removed, both joints stay near their touchdown positions and the knee bends at most 28 degrees.",
    "app_combined_neural_air": "Nine rows of traces over four seconds, two columns: every sensory synapse disconnected (left) and sensory synapses at the strengths found in air (right). Rhythm cells alternate in both columns with a plateau near 6 millivolts. Pattern cells of the hip and knee alternate; with sensory input on the bursts are shorter and the knee pattern cells overlap more. The commands to the six motor layers follow the pattern cells.",
    "app_combined_neural_ground": "The same nine rows on the ground with the trunk held. The traces in the two columns are nearly the same: sensory input changes the rhythm and pattern bursts little on the ground.",
}
for stem, text in ALT.items():
    for ext in (".pdf", ".png"):
        shutil.copyfile(RES / (stem + ext), FIG / (stem + ext))
    (FIG / (stem + ".alt.txt")).write_text("Alt text: " + text + "\n", encoding="utf-8")
    print(FIG / (stem + ".pdf"))
