"""Print file:line evidence for each directive of the 11 December second pass (read-only).

    D:\\Anaconda\\python.exe -I compliance_lines.py
"""
import subprocess
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
REPO = Path(r"D:\GitHub\Bipedal_Robot")
REL = "Documentation/Reports and Papers/Dissertation/Draft_ZCode_20261203/"
DR = REPO / REL
CH = DR / "chapters"
cache = {}


def lines(name):
    if name not in cache:
        cache[name] = (DR / name).read_bytes().decode("utf-8-sig").replace("\r\n", "\n").split("\n")
    return cache[name]


def at(name, anchor):
    hits = [n for n, l in enumerate(lines(name), 1) if anchor in l]
    print("%-18s:%-5s %s" % (name, ",".join(map(str, hits)) or "NOT FOUND", anchor[:74]))


items = [
    
    ("main.tex", "\\begin{singlespacing}"), ("main.tex", "\\setcounter{secnumdepth}{3}"),
    ("chapters/60-sns.tex", "This chapter presents the tools I built for constructing and testing neuromechanical models"),
    ("chapters/60-sns.tex", "The overall goal of this work is to place neural controllers"),
    ("chapters/60-sns.tex", "Tools (Program) & Functionality & Test"),
    ("chapters/60-sns.tex", "Model preparation scripts (Python) &"),
    ("chapters/60-sns.tex", "Conductance calculation by the functional subnetwork approach (FSA; Python) &"),
    ("chapters/60-sns.tex", "Controller fitting and parameter search (Python; the Optuna and Rustuna search libraries) &"),
    ("chapters/60-sns.tex", "SNS-Simscape block library for Simulink"),
    ("chapters/60-sns.tex", "MuJoCo--Simulink interface (adapted MathWorks blockset) &"),
    ("chapters/60-sns.tex", "Sparse neural update (Python) &"),
    ("chapters/60-sns.tex", "Compliant-tendon muscle model (Python) &"),
    ("chapters/60-sns.tex", "Knee and arm reflex demonstrations were built and run to verify"),
    ("chapters/60-sns.tex", "\\begin{sidewaystable}[p]"),
    ("chapters/60-sns.tex", "Mechanical model family & SNS name & Muscle or actuator model & Description"),
    ("chapters/60-sns.tex", "Gait2392 robots & 256- and 264-neuron circuits"),
    ("chapters/60-sns.tex", "AARL biped & 262-neuron controller with torque allocation"),
    ("chapters/60-sns.tex", "Reflex demonstrations & Six-neuron reflex circuit"),
    ("chapters/60-sns.tex", "Inverted pendulums & Antagonistic postural circuit"),
    ("chapters/60-sns.tex", "\\item[a] Hill-type muscle as implemented in AnimatLab"),
    ("chapters/60-sns.tex", "\\subsubsection{Robot2327 and Robot2372}"),
    ("chapters/60-sns.tex", "robot2327 is the 2019 version, with one actuator on each route."),
    ("chapters/60-sns.tex", "\\subsubsection{AARL Biped Converted from the Robot's Assembly}"),
    ("chapters/60-sns.tex", "Two single-joint models form the reflex demonstrations"),
    ("chapters/60-sns.tex", "The arm model holds a cup in the hand"),
    ("chapters/60-sns.tex", "\\subsection{Tests}\\label{sec:sns_curriculum_main}"),
    ("chapters/60-sns.tex", "Three calculations fix the design of a controller"),
    ("chapters/60-sns.tex", "Stage~1 hangs the model in a harness"),
    ("chapters/60-sns.tex", "Stage~3 disconnects the rhythm generator and pattern-formation layers"),
    ("chapters/60-sns.tex", "Stage~5 removes the harness."),
    ("chapters/60-sns.tex", "1 & In air, deafferented"),
    ("chapters/60-sns.tex", "5 & No harness"),
    ("chapters/60-sns.tex", "A controller can be fitted to match joint angles or to match the duration of stance"),
    ("chapters/60-sns.tex", "A separate BiW2Lvar+ test applied lift at the pelvis"),
    ("chapters/60-sns.tex", "(Appendix~\\ref{sec:app_lumbar_rhythm})"),
    ("chapters/60-sns.tex", "\\subsection{Stage 4 on the AARL Biped}"),
    ("chapters/60-sns.tex", "On robot2372, the neural circuit drove all 54 pneumatic actuator routes"),
    ("chapters/60-sns.tex", "because each part of that chain was compared with an independent reference"),
    ("chapters/60-sns.tex", "Each of these tests therefore measures both sides of a connection"),
    ("chapters/95-AppendixD.tex", "whenever the human model is loaded"),
    ("chapters/95-AppendixD.tex", "Static optimization is a tool of OpenSim."),
    ("chapters/95-AppendixD.tex", "Active force is compared because the activation sets it"),
    ("chapters/95-AppendixD.tex", "The converted model positions several path points at the knee"),
    ("chapters/95-AppendixD.tex", "\\subsubsection{Compliant-Tendon Muscle Model}"),
    ("chapters/95-AppendixD.tex", "\\subsection{Force, Damping, and Joint-Resistance Comparisons}"),
    ("chapters/95-AppendixD.tex", "\\subsubsection{Force Commanded and Force Delivered}"),
    ("chapters/95-AppendixD.tex", "\\subsubsection{Cost of a Compliant Tendon}"),
    ("chapters/95-AppendixD.tex", "\\subsection{SNS-Simscape Blocks, Signals, and the MuJoCo--Simulink Interface}"),
    ("chapters/95-AppendixD.tex", "SNS-Simscape reproduces the neuron and synapse models of SNS-Toolbox as Simulink blocks"),
    ("chapters/95-AppendixD.tex", "\\subsubsection{Neuron and Synapse Blocks}"),
    ("chapters/95-AppendixD.tex", "\\subsubsection{Sensory, Muscle, and Actuator Blocks}"),
    ("chapters/95-AppendixD.tex", "\\subsubsection{Building a Network in the Graphical Editor}"),
    ("chapters/95-AppendixD.tex", "\\subsubsection{The MuJoCo--Simulink Interface}"),
    ("chapters/95-AppendixD.tex", "\\subsubsection{Interface Tests}"),
    ("chapters/95-AppendixD.tex", "\\subsection{Virtual Harness and Support}"),
    ("chapters/95-AppendixD.tex", "\\subsection{Pressure-Driven robot2372 and the Survey Baseline}"),
    ("chapters/95-AppendixD.tex", "\\subsection{Physical Tests by Mechanical Model and Controller}"),
    ("chapters/95-AppendixD.tex", "\\subsection{Recruitment of the Lumbar Muscles by the Leg Rhythms}"),
    ("chapters/95-AppendixD.tex", "\\subsection{BiW2Lvar+ Stepping with Constant Half-Weight Support at the Torso}"),
    ("chapters/95-AppendixD.tex", "\\subsection{BiW2Lvar+ Stepping with Lift at the Pelvis}"),
    ("chapters/95-AppendixD.tex", "\\subsection{Supported Stepping with the Ground-Refined BiW2Lvar Controller}"),
    ("chapters/95-AppendixD.tex", "\\subsection{Timing Set Without Sensory Input"),
    ("chapters/95-AppendixD.tex", "\\section{Drive Reduction, Pathway Interventions, and Supported Stepping}"),
    ("chapters/95-AppendixD.tex", "Base network, afferented & Design, deafferented"),
    ("chapters/95-AppendixD.tex", "\\subsection{AARL Biped Foot Clearance with a Virtual Pelvic Harness}"),
    ("chapters/95-AppendixD.tex", "\\subsection{Hardware Interface Boundary}"),
    ("chapters/70-overall.tex", "On robot2372 the feet alternately accepted load"),
    ("chapters/70-overall.tex", "The pneumatic AARL biped identified two quantities that must be measured"),
    ("chapters/80-conclusion.tex", "The AARL biped brought the neural controller"),
    ("chapters/92-AppendixA.tex", "the rerouted robot model ("),
    ("chapters/94-AppendixC.tex", "robot2372 includes an adductor magnus attachment update"),
    ("chapters/94-AppendixC.tex", "to all 27 muscle-actuators of robot2372"),
    ("thesis.bib", "@inproceedings{fitzpatrick_prc_2020"),
    ("chapters/60-sns.tex", "\\citep{fitzpatrick_prc_2020}"),
]
for name, anchor in items:
    at(name, anchor)
head = subprocess.run(["git", "-C", str(REPO), "show", "HEAD:" + REL + "chapters/02-abstract.tex"], capture_output=True).stdout
work = (CH / "02-abstract.tex").read_bytes()
print("abstract identical to the committed text (ignoring line endings):", head.replace(b"\r\n", b"\n") == work.replace(b"\r\n", b"\n"))
for name in ("secnumdepth",):
    for f in CH.glob("*.tex"):
        for n, l in enumerate(f.read_bytes().decode("utf-8-sig").split("\n"), 1):
            if name in l:
                print("secnumdepth mention:", f.name, n)
print("remaining in 60-sns:", [a for a in ("CAD robot", "CAD model", "robot counterpart", "senses on", "senses off") if any(a in l for l in lines("chapters/60-sns.tex"))])
print("remaining in 95-AppendixD:", [a for a in ("CAD robot", "CAD model", "robot counterpart", "senses on", "senses off", "CAD linkage") if any(a in l for l in lines("chapters/95-AppendixD.tex"))])
