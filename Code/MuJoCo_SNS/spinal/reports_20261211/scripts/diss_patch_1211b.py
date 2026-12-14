"""Appendix D smoothing of 2026-12-11: four passages reordered or split after the full read-through.

    D:\\Anaconda\\envs\\myo\\python.exe diss_patch_1211b.py

Each replacement must match exactly once; nothing is written otherwise. Numbers and labels are unchanged.
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
appd = Path(r"D:/GitHub/Bipedal_Robot/Documentation/Reports and Papers/Dissertation/Draft_ZCode_20261203/chapters/95-AppendixD.tex")
EDITS = [
    # 1. line 107: one sentence of about sixty words becomes two.
    ("In the second, a constant command to the right vastus medialis gave the same knee angle, knee angular velocity, muscle path length, path velocity, and muscle force over 80 steps from \\qty{0.005}{\\second} through \\qty{0.400}{\\second} in two runs of the same MuJoCo model: one through the Simulink interface and one run directly from Python.",
     "In the second, a constant command to the right vastus medialis was sent in two runs of the same MuJoCo model, one through the Simulink interface and one directly from Python. Both runs gave the same knee angle, knee angular velocity, muscle path length, path velocity, and muscle force over 80 steps from \\qty{0.005}{\\second} through \\qty{0.400}{\\second}."),
    # 2. line 109: the rule comes before the observation; one "therefore" and one "thus".
    ("The encoder reached 1 at all 300 noninitial \\qty{5}{\\milli\\second} samples in each feedback-on and feedback-off recording. The II block therefore returned a constant \\qty{4}{\\nano\\ampere}, and the length contribution to Ia stayed constant. The velocity and force signals could still vary. The encoder therefore reaches its upper limit as soon as $L\\geq L_{\\max}-L_0$, well below $L_0$.",
     "The encoder therefore reaches its upper limit as soon as $L\\geq L_{\\max}-L_0$, well below $L_0$. It reached 1 at all 300 noninitial \\qty{5}{\\milli\\second} samples in each feedback-on and feedback-off recording. The II block thus returned a constant \\qty{4}{\\nano\\ampere} and the length contribution to Ia stayed constant, whereas the velocity and force signals could still vary."),
    # 3. line 117: the stride that was fitted is named once, with a clear antecedent.
    ("With the fitted patterns supplied as inputs, the nonspiking motor neurons reproduced \\qty{84.8}{\\percent} of the centered activation variance on the right and \\qty{84.3}{\\percent} on the left in the same recording. It contained one complete stride per leg.",
     "With the fitted patterns supplied as inputs, the nonspiking motor neurons reproduced \\qty{84.8}{\\percent} of the centered activation variance on the right and \\qty{84.3}{\\percent} on the left over the one complete stride per leg that the recording contains."),
    # 4. line 191: the result follows the topic sentence; the criteria follow the result.
    ("A deletion required at least \\qty{20}{\\milli\\second} of baseline motor activity in the stimulus window and suppression of at least half of that activity, using an activation threshold of 0.5. Phase residuals compare the final four recovered onsets with the nearest baseline onset, normalized by the baseline period. Residuals at or below 0.05 cycles were classified as non-resetting, and those at or above 0.15 as shifted; intermediate values remained indeterminate. RG and motor residuals were assessed separately. The baseline and stimulated neural and mechanical trajectories were identical before stimulus onset. The \\qty{1}{\\second} PF pulse shifted the motor pattern without resetting the RG clock, whereas the two-cycle PF pulse preserved both schedules. The duration dependence cautions against treating every motor phase shift as an RG reset.",
     "The \\qty{1}{\\second} PF pulse shifted the motor pattern without resetting the RG clock, whereas the two-cycle PF pulse preserved both schedules. The duration dependence cautions against treating every motor phase shift as an RG reset. The criteria were as follows. A deletion required at least \\qty{20}{\\milli\\second} of baseline motor activity in the stimulus window and suppression of at least half of that activity, using an activation threshold of 0.5. Phase residuals compare the final four recovered onsets with the nearest baseline onset, normalized by the baseline period. Residuals at or below 0.05 cycles were classified as non-resetting, and those at or above 0.15 as shifted; intermediate values remained indeterminate. RG and motor residuals were assessed separately. The baseline and stimulated neural and mechanical trajectories were identical before stimulus onset."),
]
s = appd.read_text(encoding="utf-8")
bad = [f"edit {i + 1} found {s.count(old)} times" for i, (old, _) in enumerate(EDITS) if s.count(old) != 1]
if bad:
    sys.exit("NOTHING WRITTEN: " + " | ".join(bad))
for old, new in EDITS:
    s = s.replace(old, new)
appd.write_text(s, encoding="utf-8", newline="\n")
keys = ("Both runs gave the same knee angle", "The encoder therefore reaches its upper limit as soon as", "over the one complete stride per leg", "The criteria were as follows.")
print("written; lines:", {k: [i + 1 for i, line in enumerate(s.split("\n")) if k in line] for k in keys})
