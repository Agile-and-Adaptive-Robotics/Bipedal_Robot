"""Port the Y7 draft's new material (foot-placement test on the pneumatic CAD robot) into the combined draft.

    D:\\Anaconda\\python.exe port_y7.py

Chapter 6: the Y7 wording for the CAD model's two implementation paragraphs, the hysteresis sentence, the CAD
placement criteria and test, the CAD results subsection's pneumatic part, the bridge wording, one Discussion
paragraph, and three pointers. Appendix D: the Y7 bridge and foot-placement subsections and the force and
joint-resistance comparison subsection. Everything ported is copied by line from the Y7 files. In the ported text,
"landing" becomes "touchdown" and "landed" becomes "came down" (Ben's term).
"""
import re
import shutil
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
Y = Path(r"C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec11_Dissertation_Y7\Source")
D = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation")
CH = D / "Draft_ZCode_20261203" / "chapters"
FIG = D / "Figures"
ych = (Y / "chapters" / "60-sns.tex").read_text(encoding="utf-8").splitlines()
yap = (Y / "chapters" / "95-AppendixD.tex").read_text(encoding="utf-8").splitlines()


def L(lines, n):
    return lines[n - 1]


def fix(text):
    text = re.sub(r"\blandings\b", "touchdowns", text)
    text = re.sub(r"\blanding\b", "touchdown", text)
    text = re.sub(r"\bto land\b", "to come down", text)
    text = re.sub(r"\blanded\b", "came down", text)
    text = text.replace("Landing", "Touchdown")
    return text


assert L(ych, 186).startswith("\\paragraph{SNS-Simscape implementation.} Importing the assembly")
assert L(ych, 188).startswith("\\paragraph{MuJoCo implementation.} A 262-neuron")
assert L(ych, 190).startswith("The route geometry determines")
assert L(ych, 192).startswith("Two implementations of the pneumatic model")
assert L(ych, 251).startswith("The CAD tests distinguished")
assert L(ych, 253).startswith("The placement test compared")
assert L(ych, 293).startswith("The pressure-driven CAD robot met the forward placement")
assert L(ych, 315).startswith("In a separate test through the MuJoCo--Simulink bridge")
assert L(ych, 365).startswith("The CAD robot illustrates why a test of foot placement")
assert L(yap, 635).startswith("\\subsubsection{Closed-Loop Test Through the MuJoCo--Simulink Bridge}")
assert L(yap, 695) == "" or L(yap, 696).startswith("\\subsection{Pressure-Driven Robot Counterpart}")
assert L(yap, 919).startswith("\\subsection{Force and Joint-Resistance Comparisons}")

ch = CH / "60-sns.tex"
c = ch.read_text(encoding="utf-8")
lines = c.split("\n")


def find(prefix):
    hits = [i for i, x in enumerate(lines) if x.startswith(prefix)]
    assert len(hits) == 1, (prefix, len(hits))
    return hits[0]


# 1. CAD model implementation paragraphs
a = find("\\paragraph{SNS-Simscape implementation.}")
b = find("\\paragraph{MuJoCo implementation.}")
assert b == a + 2
lines[a:b + 1] = [fix(L(ych, 186)), "", fix(L(ych, 188)), "", fix(L(ych, 190)), "", fix(L(ych, 192))]
# 2. model table row
i = find("AARL robot (CAD) &")
assert lines[i].count("One foot loaded while the other clears the ground & CAD import") == 1
lines[i] = lines[i].replace("One foot loaded while the other clears the ground & CAD import", "One foot loaded while the other clears the ground, then the foot placed ahead of the hip & CAD import")
# 3. hysteresis sentence and force-cost pointer
i = find("\\paragraph{Braided pneumatic actuators.}")
old = "The static force law assigns a single force at each pressure and length, so it contains no hysteresis."
assert lines[i].count(old) == 1
lines[i] = lines[i].replace(old, old + " The pneumatic CAD model approximated hysteresis by adjusting that force according to the recent history of BPA shortening and lengthening (Appendix~\\ref{sec:app_cad_supported_stance}).")
old = "A separate sensitivity test varied the delivered force with filtered route velocity, an assumed stand-in"
assert lines[i].count(old) == 1
lines[i] = lines[i].replace(old, "A separate sensitivity test varied the delivered force with filtered route velocity (Appendix~\\ref{sec:app_force_cost}), an assumed stand-in")
# 4. CAD criteria and placement test after the thresholds paragraph
i = find("The score of a ground trial rests on thresholds")
old = " The CAD robot has its own mass, foot geometry, and qualifying criteria (Appendix~\\ref{sec:app_cad_supported_stance})."
assert lines[i].count(old) == 1
lines[i] = lines[i].replace(old, "")
lines[i + 1:i + 1] = ["", fix(L(ych, 251)), "", fix(L(ych, 253))]
# 6. results: pneumatic part of the CAD subsection
k = [j for j, x in enumerate(lines) if "{cad_bpa_comparison.pdf}" in x and j < 400]
assert len(k) == 1
start = k[0] - 2
assert lines[start] == "\\begin{figure}[!htb]", lines[start]
end = [j for j, x in enumerate(lines) if x.startswith("Running the same pneumatic model directly in Python")]
assert len(end) == 1
block = [fix(x) for x in ych[292:315]]
lines[start:end[0] + 1] = block
# 7. bridge wording
hits = [j for j, x in enumerate(lines) if "In the pneumatic CAD trial, the bridge also returned" in x]
assert len(hits) == 1
lines[hits[0]] = lines[hits[0]].replace("In the pneumatic CAD trial, the bridge also returned", "In the CAD test through Simulink, the bridge also returned")
# 8. Discussion paragraph at the end of the transferring section
i = find("The transfer of the controller of \\citet{dirusso_investigating_2023}")
lines[i + 1:i + 1] = ["", fix(L(ych, 365))]
# 9. force-cost pointer in the computational performance paragraph
hits = [j for j, x in enumerate(lines) if x.startswith("Tendon compliance increased the time required to replay")]
assert len(hits) == 1 and lines[hits[0]].rstrip().endswith(".")
lines[hits[0]] = lines[hits[0]].rstrip() + " Appendix~\\ref{sec:app_force_cost} gives the loading conditions and mechanical response for these comparisons."
# 10. pointer to the combined-controller results
hits = [j for j, x in enumerate(lines) if "holds the curriculum results for each model in Table" in x]
assert len(hits) == 1 and lines[hits[0]].rstrip().endswith(".")
lines[hits[0]] = lines[hits[0]].rstrip() + " Appendix~\\ref{sec:app_combined_design} reports a later pass on BiW2Lvar+ in which the timing was set with the sensory input disconnected, the sensory strengths were found in air, and the support was reduced on the ground."
ch.write_text("\n".join(lines), encoding="utf-8")

ap = CH / "95-AppendixD.tex"
s = ap.read_text(encoding="utf-8")
anchor = "\\subsection{Partial Transfer of the Di Russo Controller to Gait2392}"
assert s.count(anchor) == 1 and "sec:app_cad_placement" not in s
block = "\n".join(fix(x) for x in yap[634:695]).strip("\n")
s = s.replace(anchor, block + "\n\n" + anchor)
tail = "\n".join(fix(x) for x in yap[918:929]).strip("\n")
s = s.rstrip("\n") + "\n\n" + tail + "\n"
ap.write_text(s, encoding="utf-8")

for stem in ("cad_bpa_stepping", "cad_landings"):
    for ext in (".pdf", ".alt.txt"):
        shutil.copyfile(Y / "figs" / "60-sns" / (stem + ext), FIG / "60-sns" / (stem + ext))
for ext in (".pdf", ".alt.txt"):
    shutil.copyfile(Y / "figs" / "95-AppendixD" / ("cad_bpa_comparison" + ext), FIG / "95-AppendixD" / ("cad_bpa_comparison" + ext))
old = FIG / "60-sns" / "cad_bpa_comparison.pdf"
if old.exists():
    old.unlink()
print("ported: Chapter 6 (10 edits), Appendix D (two blocks), figures: cad_bpa_stepping, cad_landings in 60-sns; cad_bpa_comparison moved to 95-AppendixD")
