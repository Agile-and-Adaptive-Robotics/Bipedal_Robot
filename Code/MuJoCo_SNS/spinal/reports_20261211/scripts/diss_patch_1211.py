"""Dissertation edits of 2026-12-11: one Chapter 6 paragraph (queue sections 1 and 3a) and plain wording in Appendix D.

    D:\\Anaconda\\envs\\myo\\python.exe diss_patch_1211.py

Every replacement must match exactly once; the script stops before writing if any does not. The two files are the
build set of Draft_ZCode_20261203. Nothing else in them changes.
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
D = Path(r"D:/GitHub/Bipedal_Robot/Documentation/Reports and Papers/Dissertation/Draft_ZCode_20261203/chapters")
ch6, appd = D / "60-sns.tex", D / "95-AppendixD.tex"

ANCHOR = "On the Gait2392 robot counterpart, the neural circuit drove all 54 pneumatic actuator routes during a"
PARA = ("On the Gait2392 human model, the fitted BiW2Lvar+ controller stepped in place under the pelvic harness, clearing the right foot "
        "five times and the left four while the harness supplied about \\qty{38}{\\percent} of body weight (Appendix~\\ref{sec:gait_library_results}). "
        "Two additions to that controller were then tested with the same harness. Pathways from the muscle sensors to the rhythm cells, the "
        "interneurons, and the pattern-formation cells carried \\qtyrange{5}{10}{\\percent} of the conductance of the W2Lvar network (888 cells), "
        "and all four settings were accepted with \\qtyrange{36.8}{37.6}{\\percent} of body weight supported. At \\qty{4}{\\percent}, with the "
        "pathways reaching the interneurons only, the trial was also accepted. No stronger setting was accepted: at \\qty{15}{\\percent} the feet "
        "cleared two and three times, at \\qty{20}{\\percent} and \\qty{30}{\\percent} not at all, and at \\qty{50}{\\percent} and \\qty{100}{\\percent} once each. "
        "Pattern-formation layers for hip rotation, hip abduction, the foot, and the toe were then added "
        "at low strength. Hip rotation alone was accepted with \\qty{1.2}{\\percent} of body weight on the vertical spring and \\qty{36.2}{\\percent} "
        "on the spring and the prescribed lift together, and all four layers with \\qty{1.7}{\\percent} and \\qty{36.7}{\\percent}. Hip abduction "
        "alone was accepted but needed \\qty{10.2}{\\percent} and \\qty{45.2}{\\percent}.")

APP = [
    ("I therefore modeled fixed mounting offsets and cable extensions to put each BPA within its operating range. These are mounting assumptions for the simulation.",
     "I therefore assumed a fixed starting contraction for each BPA and cable extensions that put each BPA within its operating range. These are assumptions about how each BPA would be installed."),
    ("Mounting each survey design on the mirrored robot required assumed lengths of free cable and fixed path. Those dimensions must be checked on the physical robot before using the model to select a mounting.",
     "Installing each survey design on the mirrored robot required assumed lengths of free cable and fixed path. Those dimensions must be checked on the physical robot before using the model to choose where each BPA is installed."),
    ("whereas the gastrocnemius would require a change in mounting or routing to develop force at those postures.",
     "whereas the gastrocnemius would require a change in how far contracted it starts, or in its routing, to develop force at those postures."),
    ("and both estimates depend on mounting span and compliance.",
     "and both estimates depend on the installed span and on compliance."),
]

s6 = ch6.read_text(encoding="utf-8")
sd = appd.read_text(encoding="utf-8")
problems = []
if s6.count(ANCHOR) != 1:
    problems.append(f"Chapter 6 anchor found {s6.count(ANCHOR)} times")
if "stepped in place under the pelvic harness, clearing the right foot" in s6:
    problems.append("Chapter 6 paragraph already present")
for old, _ in APP:
    if sd.count(old) != 1:
        problems.append(f"Appendix D sentence found {sd.count(old)} times: {old[:50]}")
if problems:
    sys.exit("NOTHING WRITTEN: " + " | ".join(problems))
s6 = s6.replace(ANCHOR, PARA + "\n\n" + ANCHOR)
for old, new in APP:
    sd = sd.replace(old, new)
ch6.write_text(s6, encoding="utf-8", newline="\n")
appd.write_text(sd, encoding="utf-8", newline="\n")
print("written: 60-sns.tex one paragraph inserted before line with the robot counterpart; 95-AppendixD.tex four sentences reworded")
print("line of the new paragraph:", [i + 1 for i, line in enumerate(s6.split("\n")) if line.startswith("On the Gait2392 human model")])
print("lines reworded:", [i + 1 for i, line in enumerate(sd.split("\n")) if "starting contraction" in line or "Installing each survey" in line or "how far contracted it starts" in line or "installed span" in line])
