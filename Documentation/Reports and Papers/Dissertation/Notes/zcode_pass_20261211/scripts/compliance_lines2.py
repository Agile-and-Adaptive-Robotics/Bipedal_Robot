"""Line evidence for the final pass: the rebuilt 6.3.3, the CAD port, and flagged-word scan.

    D:\\Anaconda\\python.exe compliance_lines2.py
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
CH = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters")
F = {n: CH.joinpath(n).read_text(encoding="utf-8").split("\n") for n in ("60-sns.tex", "95-AppendixD.tex", "70-overall.tex", "80-conclusion.tex", "02-abstract.tex")}
for n in F:
    F[n] = [x for x in F[n]]


def where(name, needle):
    return [i + 1 for i, x in enumerate(F[name]) if needle in x]


ITEMS = [
    ("60-sns.tex", "\\subsection{Stage 4 on the BiW2Lvar+ Human Model}"),
    ("60-sns.tex", "\\subsection{Stage 4 on the CAD Robot}"),
    ("60-sns.tex", "holds the curriculum results for each model in Table"),
    ("60-sns.tex", "\\subsection{Resetting and Non-Resetting Deletions}"),
    ("60-sns.tex", "The easiest place to see a resetting deletion"),
    ("60-sns.tex", "comes from the work of \\citet{deng_neumomechanical_2019}"),
    ("60-sns.tex", "comes from the work of \\citet{deng_neuromechanical_2019}"),
    ("60-sns.tex", "In that model, stimulation at the pattern-formation level"),
    ("60-sns.tex", "On level ground with a virtual pelvic harness, W2L heel strikes"),
    ("60-sns.tex", "The Gait2392 stimulation test examined"),
    ("60-sns.tex", "The remaining resetting and non-resetting tests are in Appendix"),
    ("60-sns.tex", "\\subsection{Computational Performance}"),
    ("60-sns.tex", "shortening and lengthening (Appendix~\\ref{sec:app_cad_pneumatic})"),
    ("95-AppendixD.tex", "\\subsection{CAD Robot Foot Clearance with a Virtual Pelvic Harness}"),
    ("95-AppendixD.tex", "The first test with pressure-driven actuators on the CAD model"),
    ("95-AppendixD.tex", "\\subsubsection{Pneumatic Actuation of the CAD Linkage}"),
    ("95-AppendixD.tex", "\\label{tab:cad_bpa_counts}"),
    ("95-AppendixD.tex", "The pressure command was limited to"),
    ("95-AppendixD.tex", "Replaying the ideal knee motion showed how filling time"),
    ("95-AppendixD.tex", "\\label{fig:cad_cam_transfer}"),
    ("95-AppendixD.tex", "\\subsubsection{Closed-Loop Test Through the MuJoCo--Simulink Bridge}"),
    ("95-AppendixD.tex", "\\subsubsection{Forward Foot Placement in MuJoCo}"),
    ("70-overall.tex", "identified two quantities that must be checked"),
    ("80-conclusion.tex", "brought the neural controller, the BPA force model"),
    ("02-abstract.tex", "144 simulated BPAs"),
]
for name, needle in ITEMS:
    print(f"{name}: {needle[:62]!r}: line {where(name, needle)}")
print("--- labels referenced by the end list of 6.3.3 exist in the chapters")
alltex = "\n".join("\n".join(v) for v in F.values())
for lab in ("sec:rybak_verification", "sec:app_layer_stimulus", "sec:app_w2l_perturbations", "sec:app_biw2l_stimulus", "sec:app_current_noise", "sec:app_dirusso_attempt", "sec:app_postural_pendulums", "sec:app_cad_pneumatic", "sec:redesign_physical", "tab:layer_stimulus", "tab:cad_bpa_counts", "fig:cad_cam_transfer", "tab:survey_dofs_sizes", "tab:capability_by_site"):
    print(f"   {lab}: defined {alltex.count(chr(92) + 'label{' + lab + '}')} time(s)")
print("--- flagged-word scan (line numbers)")
for name, L in F.items():
    for pat in ("selected", r"\blanding", r"\blanded", "held-out", "hold-out", r"\bPlant\b", r"\bwe\b", r"\bour\b", "sleeve", r"\bbasin\b", "\u2014", "\u2013", "mounting", "touchdown"):
        hits = [i + 1 for i, x in enumerate(L) if re.search(pat, x)]
        if hits:
            print(f"   {name} /{pat}/: {hits[:14]}")
print("lines:", {n: len(v) for n, v in F.items()})
