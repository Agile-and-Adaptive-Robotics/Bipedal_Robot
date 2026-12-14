"""Line evidence for the directive compliance file of the combined draft.

    D:\\Anaconda\\python.exe compliance_lines.py
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
CH = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters")
ch6 = CH.joinpath("60-sns.tex").read_text(encoding="utf-8").splitlines()
apd = CH.joinpath("95-AppendixD.tex").read_text(encoding="utf-8").splitlines()


def where(lines, needle):
    return [i + 1 for i, x in enumerate(lines) if needle in x]


ITEMS = [
    ("Chapter opening on hand tuning in AnimatLab", ch6, "Hand tuning a neural controller in AnimatLab"),
    ("6.1 heading", ch6, "\\section{The Controller-Transfer Problem}"),
    ("D1 heading retitled", ch6, "Force, Damping, and Stiffness Models"),
    ("D1 damping paragraph", ch6, "Damping enters the coupled model"),
    ("D1 ideal tension actuator", ch6, "The ideal tension actuator applies a requested tensile force"),
    ("D1 pressure-command adapter", ch6, "A pressure-command adapter maps normalized MN output"),
    ("D1 force-command adapter", ch6, "A force-command adapter treats MN output"),
    ("D1 hysteresis (Y7 sentence)", ch6, "approximated hysteresis by adjusting that force"),
    ("D1 sensitivity-test pointer", ch6, "varied the delivered force with filtered route velocity (Appendix"),
    ("D2 topic sentence", ch6, "Each test couples an automated protocol to a score"),
    ("D2 reference database", ch6, "A reference database of gaits supplies"),
    ("D2 own benchmarks", ch6, "benchmarks of my own choosing"),
    ("D3 heading", ch6, "Replication of Existing Models from the Literature"),
    ("D3 validation argument", ch6, "validates the tools in part"),
    ("D3 Rybak", ch6, "In the two-level model of \\citet{rybak_modelling_2006}"),
    ("D3 exact reproduction expectation", ch6, "should reproduce it exactly"),
    ("D3 AnimatLab rebuild", ch6, "Rebuilding an AnimatLab walker in MuJoCo"),
    ("D3 tutorial circuits", ch6, "I rebuilt two of the tutorial circuits"),
    ("D3 reduced Deng controller defined", ch6, "fourteen-neuron copy of the circuit"),
    ("D4 pointer paragraph", ch6, "holds the curriculum results for each model in Table"),
    ("D4 pointer to the combined-controller section", ch6, "reports a later pass on BiW2Lvar+"),
    ("D5 pointer paragraph", ch6, "Similar deletions and perturbations on the other models"),
    ("D6 performance paragraph", ch6, "Tendon compliance increased the time required"),
    ("D6 force-cost pointer", ch6, "gives the loading conditions and mechanical response for these comparisons"),
    ("7a heading", ch6, "\\subsection{Validation of Tools}"),
    ("7b heading", ch6, "\\subsection{Transferring Between Models}"),
    ("7c heading", ch6, "\\subsection{Modifying Sensory and Mechanical Support}"),
    ("7c topic sentence", ch6, "A change to the sensory pathways, the neural drive, or the mechanical support"),
    ("7d heading", ch6, "\\subsection{Opportunities for Further Integration}"),
    ("7d application sentence", ch6, "A single application could combine"),
    ("7e heading", ch6, "\\subsection{Opportunities for Further Investigation}"),
    ("7e closing segue", ch6, "Chapter~\\ref{"),
    ("8 optimized settings rerun", ch6, "Optimized settings were rerun"),
    ("8 results opening", ch6, "On the Gait2392 human model and on the CAD model of the robot"),
    ("Y7 CAD criteria", ch6, "The CAD tests distinguished lifting a foot"),
    ("Y7 placement test", ch6, "The placement test compared two pressure-driven"),
    ("Y7 CAD implementation paragraphs", ch6, "\\paragraph{MuJoCo implementation.} A 262-neuron"),
    ("Y7 placement results", ch6, "met the forward placement criterion on eight of twelve touchdowns"),
    ("Y7 discussion paragraph", ch6, "The CAD robot illustrates why a test of foot placement"),
    ("CAD opening (ideal trial)", ch6, "The CAD model alternately cleared and loaded each foot"),
    ("bridge wording", ch6, "In the CAD test through Simulink"),
    ("knee reflex result (three sentences)", ch6, "The pulse increased force in the vastus medialis and at first"),
    ("arm reflex result (merged closing)", ch6, "With feedback, the biceps Ia pathway excited"),
    ("bridge block without banned word", ch6, "through one block. The block loads"),
    ("Appendix D combined section", apd, "\\subsection{Timing Set Without Sensory Input"),
    ("Appendix D air table", apd, "\\label{tab:app_combined_air}"),
    ("Appendix D ground table", apd, "\\label{tab:app_combined_ground}"),
    ("Appendix D neural air figure", apd, "\\label{fig:app_combined_neural_air}"),
    ("Appendix D neural ground figure", apd, "\\label{fig:app_combined_neural_ground}"),
    ("Appendix D overlay figure", apd, "\\label{fig:app_combined_overlay}"),
    ("Appendix D Y7 bridge section", apd, "\\subsubsection{Closed-Loop Test Through the MuJoCo--Simulink Bridge}"),
    ("Appendix D Y7 placement section", apd, "\\subsubsection{Forward Foot Placement in MuJoCo}"),
    ("Appendix D force-cost section", apd, "\\subsection{Force and Joint-Resistance Comparisons}"),
]
for title, lines, needle in ITEMS:
    print(f"{title}: line {where(lines, needle)}")
print("chapter lines:", len(ch6), "| appendix D lines:", len(apd))
for pat in ("selected", r"\bwe\b", r"\bour\b", "landing", "landed", "Plant"):
    print(f"chapter hits for /{pat}/:", [i + 1 for i, x in enumerate(ch6) if re.search(pat, x)])
