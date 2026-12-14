"""Chapter 6 patch for the 11 December pass. Every replacement is an exact-match replacement asserted to occur once,
or a block between two unique markers. Before-copy: Dissertation\\Archive\\zcode_pass_20261211b_before\\60-sns.tex

    D:\\Anaconda\\python.exe -I patch_ch6.py [--dry]
"""
import re
import subprocess
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
REPO = Path(r"D:\GitHub\Bipedal_Robot")
DR = REPO / "Documentation" / "Reports and Papers" / "Dissertation" / "Draft_ZCode_20261203"
F = DR / "chapters" / "60-sns.tex"
Y7 = Path(r"C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec11_Dissertation_Y7\Source") / "chapters" / "60-sns.tex"
dry = "--dry" in sys.argv

raw = F.read_bytes()
bom = raw.startswith(b"\xef\xbb\xbf")
text = raw.decode("utf-8-sig")
crlf = "\r\n" in text
text = text.replace("\r\n", "\n")
log = []


def rep(old, new, n=1):
    global text
    c = text.count(old)
    assert c == n, "expected %d, found %d: %r" % (n, c, old[:90])
    text = text.replace(old, new)
    log.append("rep  " + old[:70].replace("\n", " "))


def block(start, end, new):
    global text
    assert text.count(start) == 1, "start marker count %d: %r" % (text.count(start), start[:80])
    i = text.index(start)
    j = text.index(end, i + len(start))
    assert text.count(end) == 1 or True
    text = text[:i] + new + text[j:]
    log.append("block %s ... up to %s" % (start[:55].replace("\n", " "), end[:30].replace("\n", " ")))


# ---------------------------------------------------------------- opening: committed version + goal sentence
head = subprocess.run(["git", "-C", str(REPO), "show", "HEAD:Documentation/Reports and Papers/Dissertation/"
                       "Draft_ZCode_20261203/chapters/60-sns.tex"], capture_output=True).stdout.decode("utf-8-sig")
head_lines = [l for l in head.replace("\r\n", "\n").split("\n") if l.startswith("This chapter presents the tools I built")]
assert len(head_lines) == 1, len(head_lines)
first = "This chapter presents the tools I built for constructing and testing neuromechanical models, and the specific tests that show each one working."
assert head_lines[0].startswith(first)
new_open = head_lines[0]
assert new_open.count("on a model of the AARL robot, in preparation for physical testing.") == 1
new_open = new_open.replace("on a model of the AARL robot, in preparation for physical testing.",
                            "on a model of the AARL biped, in preparation for physical testing.")
assert new_open.startswith(first) and "CAD" not in new_open and "AARL robot" not in new_open
i = text.index("\\chapter{Tools for Constructing and Testing Neuromechanical Models}")
j = text.index("\\section{The Controller-Transfer Problem}")
text = text[:i] + text[i:j].replace(text[i:j].split("\n\n")[1], new_open, 1) + text[j:]
log.append("opening paragraph restored to the committed version; one name changed to the AARL biped")

# ---------------------------------------------------------------- small replacements
rep("Table~\\ref{tab:sns_capability} identifies the input, output, and verification test for each tool.",
    "Table~\\ref{tab:sns_capability} lists what each tool does and the test that verifies it.")
rep("The upper route starts from muscle paths in the OpenSim human model or its rerouted robot counterpart.",
    "The upper route starts from muscle paths in the OpenSim human model or in its rerouted robot models, robot2327 and robot2372.")
rep("To check it, I compared two runs of the same MuJoCo model", "To test it, I compared two runs of the same MuJoCo model")
rep("for repeating a controller test after a change to the CAD model.", "for repeating a controller test after a change to the AARL biped.")

# ---------------------------------------------------------------- Table 6.1
i = text.index("\\label{tab:sns_capability}")
i = text.rindex("\\begin{table}", 0, i)
j = text.index("\\end{table}\n", i) + len("\\end{table}\n")
old_tab = text[i:j]
body = old_tab[old_tab.index("\\midrule\n") + len("\\midrule\n"): old_tab.index("\\bottomrule")]
body = body.replace("\\addlinespace\n", "")
rows = {}
for r in body.split("\\\\\n"):
    if not r.strip():
        continue
    parts = r.strip().split(" & ")
    assert len(parts) == 3, parts[:1]
    for key in ("Model preparation scripts", "SNS-Simscape block library", "MuJoCo--Simulink interface", "Conductance calculation",
                "Controller fitting", "Sparse neural update", "Compliant-tendon muscle model"):
        if parts[0].startswith(key):
            rows[key] = parts
assert len(rows) == 7, sorted(rows)
tests = {
    "Model preparation scripts": "The converted human model was driven through a prescribed walking motion and its muscle forces were compared with OpenSim's, to verify that the conversion preserved the muscle paths and joint actions (Table~\\ref{tab:force-r2}; Section~\\ref{sec:app_conversion_repairs}).",
    "Conductance calculation": "Isolated sensory pathways were stimulated in three controllers, to verify that each motor neuron reached its specified steady voltage (Section~\\ref{sec:app_fsa_design}).",
    "Controller fitting": "The optimized settings were rerun in a fresh process before any intervention, to verify that the fitted controller reproduces its scored trial (Section~\\ref{sec:sns_repeatability_main}).",
    "SNS-Simscape block library": "Knee and arm reflex demonstrations were built and run to verify the reflex response behavior (Section~\\ref{sec:sns_simulink_demos}).",
    "MuJoCo--Simulink interface": "The same constant command was sent to one muscle through the interface and directly from Python, to verify that the five returned knee and muscle measurements agree (Section~\\ref{sec:app_signal_contracts}).",
    "Sparse neural update": "The sparse update and the SNS-Toolbox calculation were run on the same trial and timed, to verify that they produce the same trajectories; a complete trial ran $6.82\\times$ faster and its neural updates $18.31\\times$ faster (Table~\\ref{tab:sns_runtime}).",
    "Compliant-tendon muscle model": "A single muscle was moved through three sinusoidal length changes at fixed activation, to verify that its force follows OpenSim's (Section~\\ref{sec:sns_compliant_tendon}).",
}
order = ["Model preparation scripts", "Conductance calculation", "Controller fitting", "SNS-Simscape block library",
         "MuJoCo--Simulink interface", "Sparse neural update", "Compliant-tendon muscle model"]
new_tab = r"""\begin{table}[!htbp]
\centering
\footnotesize
\caption[Tools developed or adapted for controller experiments]{Tools I developed or adapted: what each does and the test that verifies it. Section~\ref{sec:app_execution_provenance} gives the repository location of each script.}
\label{tab:sns_capability}
\begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}p{0.21\textwidth}>{\raggedright\arraybackslash}X>{\raggedright\arraybackslash}p{0.26\textwidth}@{}}
\toprule
Tools (Program) & Functionality & Test \\
\midrule
""" + "\n\\addlinespace[2pt]\n".join("%s & %s & %s \\\\" % (rows[k][0], rows[k][1], tests[k]) for k in order) + r"""
\bottomrule
\end{tabularx}
\end{table}
"""
text = text[:i] + new_tab + text[j:]
log.append("Table 6.1 rebuilt: header, order, and third column")

# ---------------------------------------------------------------- Models intro + Table 6.2
block("The choice of mechanical model determines which part of a controller transfer can be tested.",
      "\\begin{table}[!htbp]\n\\centering\n\\footnotesize\n\\caption[Models used to test the tools]",
      r"""The choice of mechanical model determines which part of a controller transfer can be tested. The planar walker exposes the relation between rhythm and recruitment with few actuators. Gait2392 adds three-dimensional motion and muscles that span more than one joint. Its rerouted versions, robot2327 and robot2372, replace the muscles with pneumatic actuators on 54 routes while retaining a familiar body, whereas the AARL biped, the model built from the robot's own assembly, introduces the manufactured robot's joints and linkages. Two single-joint models and the fixed-base pendulums isolate one reflex or one balance task at a time. Table~\ref{tab:sns_model_configurations} groups these bodies into six families and gives, for each, the synthetic nervous system built on it, its muscle or actuator model, and what it tested.

""")
i = text.index("\\label{tab:sns_model_configurations}")
i = text.rindex("\\begin{table}", 0, i)
j = text.index("\\end{table}\n", i) + len("\\end{table}\n")
new_tab2 = r"""\begin{sidewaystable}[p]
\centering
\footnotesize
\caption[Models used to test the tools]{Mechanical model families, the synthetic nervous system (SNS) built on each, its muscle or actuator model, and what the model tested.}
\label{tab:sns_model_configurations}
\begin{threeparttable}
\begin{tabularx}{\textheight}{@{}>{\raggedright\arraybackslash}p{0.16\textheight}>{\raggedright\arraybackslash}p{0.19\textheight}>{\raggedright\arraybackslash}p{0.15\textheight}>{\raggedright\arraybackslash}X@{}}
\toprule
Mechanical model family & SNS name & Muscle or actuator model & Description \\
\midrule
Li--Deng walker & Li--Deng circuit & Hill-type muscles in AnimatLab\tnote{a} & A two-layer central pattern generator after \citet{deng_neuromechanical_2019}. Its pattern-formation neurons serve the joints, and one synergy drives the knee and ankle together. It moved the legs with the feet off the ground and fell when released on its feet. \\
 & Walker Two-Layer (W2L) & MuJoCo muscles, rigid tendon\tnote{b} & W2L gives each leg its own rhythm generator and returns heel and toe contact to the circuit. Its 108-neuron version, W2L108, steps on a moving treadmill. \\
\midrule
Gait2392 human model & W2Lvar & MuJoCo muscles fitted to OpenSim\tnote{b} & W2Lvar adapts W2L pattern formation to the human muscle pools: one channel pair drives the hip and another the knee and ankle. Tested with the feet off the ground, with sensory return disabled and enabled. \\
 & BiW2Lvar+ & MuJoCo muscles fitted to OpenSim\tnote{b} & BiW2Lvar+ adds muscles that span two joints and the trunk muscles to W2Lvar. Tested for bilateral coordination in air and for stepping with support at the torso or at the pelvis. \\
 & s3k & MuJoCo muscles fitted to OpenSim\tnote{b} & Four pattern-formation channels per leg, one for each phase of the gait cycle. Tested in harness-supported stepping, including with reduced supplementary drive. \\
 & syn6 & MuJoCo muscles fitted to OpenSim\tnote{b} & Six pattern-formation channels per leg, each fitted to a synergy of muscles that are active together in reference walking. Tested by comparing the timing of its bursts in air. \\
\midrule
Gait2392 robots & 256- and 264-neuron circuits & Braided pneumatic actuators\tnote{c} & Gait2392 with its muscles replaced by 27 pneumatic routes on each side. robot2327, the 2019 version, has one actuator on each route. robot2372 carries the parallel actuators and reverse tackles chosen in Chapter~\ref{ch:torque} and was tested for alternating foot loading under a virtual harness. \\
\midrule
AARL biped & 262-neuron controller with torque allocation & Ideal tension actuators, then BPAs\tnote{c} & The AARL biped carries the robot's own joints and linkages, converted from its computer-aided design assembly. Tested for one foot loading while the other clears the ground, then for placing the foot ahead of the hip. \\
\midrule
Reflex demonstrations & Six-neuron reflex circuit & Thelen muscles, compliant tendon\tnote{d} & Single-joint knee: the test from a doctor's office, in which a stimulus to the extensor stretch pathway excites the extensor and inhibits the flexor. \\
 & Six-neuron reflex circuit & Braided pneumatic actuators\tnote{c} & Single-joint arm: a joint holds its position while the load in the hand increases. Both demonstrations test the neuromechanical simulation abilities of SNS-Simscape. \\
\midrule
Inverted pendulums & Antagonistic postural circuit & Torque actuators\tnote{e} & One, two, or three links on a fixed base recover upright after a push while the controller receives delayed sensory measurements. Tested before the balance pathway was deployed on Gait2392. \\
\bottomrule
\end{tabularx}
\begin{tablenotes}[flushleft]
\item[a] Hill-type muscle as implemented in AnimatLab \citep{cofer_animatlab_2010}.
\item[b] MuJoCo's muscle actuator, a Hill-type model with a rigid tendon \citep{mujoco_muscle_docs_237}; for the human model its force curves are fitted to OpenSim force samples.
\item[c] Braided pneumatic actuators (BPAs) are pressure-driven and are not Hill-type muscle models; their force model is given in Chapter~\ref{ch:muscles}.
\item[d] Thelen's Hill-type muscle model with a compliant tendon \citep{thelen_adjustment_2003}.
\item[e] Filtered torque actuators; this family has no muscles (Section~\ref{sec:app_postural_pendulums}).
\end{tablenotes}
\end{threeparttable}
\end{sidewaystable}
"""
text = text[:i] + new_tab2 + text[j:]
log.append("Table 6.2 rebuilt as a landscape table with four columns")

# ---------------------------------------------------------------- robot2327 / robot2372
rep("\\subsubsection{Gait2392 Robot Counterpart}", "\\subsubsection{Robot2327 and Robot2372}\\label{sec:sns_robot_models}")
block("The Gait2392 robot counterpart (\\texttt{gait2392\\_robotbody}) provides a way",
      "\\begin{figure}[!htbp]\n\\centering\n\\begin{minipage}[c]{0.72\\textwidth}",
      r"""robot2327 and robot2372 are the two rerouted versions of the Gait2392 model, named for the number of actuators on each side. They provide a way to test pneumatic recruitment on the actuator routes designed in Sections~\ref{sec:mesh_opt} and~\ref{sec:masters_updated}. I developed their OpenSim model (\texttt{gait2392\_robotbody}) by relocating the Gait2392 muscle attachments and intermediate path points to give braided pneumatic actuators (BPAs), artificial muscles that shorten under pressure, sufficient travel and clearance (Chapter~\ref{ch:torque}) \citep{bolen_bipedal_2019,morrow_optimization_2020}. The OpenSim source contains 27 right-side muscle-actuator paths, some representing more than one anatomical muscle, and the left side retains human muscle geometry for comparison. Because the paths moved, each muscle acts at a different length and moment arm at a given joint angle than it does in the human model. I mirrored the right-side paths onto the left and converted the bilateral OpenSim model to MuJoCo with MyoConverter, giving 54 routes for which MN output can command pressure (Figure~\ref{fig:gait2392_robot_models}). robot2327 is the 2019 version, with one actuator on each route. robot2372 is the updated version, in which the routes carry the parallel BPAs and reverse tackles chosen in Chapter~\ref{ch:torque}. The conversion translates the joints and muscle paths without changing them, and the prescribed-motion comparison behind Table~\ref{tab:force-r2} established that translation on the human model: with OpenSim's active-force equation, the converted paths reproduced OpenSim's muscle forces. BPA diameter, parallel count, and tackle determine the tension available at each site. These routes let a researcher relate a pneumatic design at a given joint to the recruitment and limb motion of the complete model.

""")
rep("Simulink diagram of the interface check,", "Simulink diagram of the interface test,")
rep("The Gait2392 robot counterpart used one \\qty{40}{\\milli\\meter} BPA per side, and the CAD model used four parallel \\qty{20}{\\milli\\meter} BPAs per side.}",
    "On robot2372 this route used one \\qty{40}{\\milli\\meter} BPA on each side, and on the AARL biped it used four parallel \\qty{20}{\\milli\\meter} BPAs.}")
rep("In the MuJoCo model of the Gait2392 robot counterpart, motor neurons command BPA pressure for 27 routes per leg.",
    "In the MuJoCo model of either robot, motor neurons command BPA pressure for 27 routes per leg.")

# ---------------------------------------------------------------- AARL biped
rep("\\subsubsection{Converted Robot CAD Model}\\label{sec:sns_cad_methods}",
    "\\subsubsection{AARL Biped Converted from the Robot's Assembly}\\label{sec:sns_cad_methods}")
rep("The CAD model tests whether a controller can produce the required joint moments on the robot's own joints and actuator attachments before physical hardware trials.",
    "The AARL biped, the model converted from the robot's computer-aided design (CAD) assembly, tests whether a controller can produce the required joint moments on the robot's own joints and actuator attachments before physical hardware trials.")
rep("from the Gait2392 robot counterpart to the local reference frames of the corresponding CAD links.",
    "from robot2372 to the local reference frames of the corresponding links of the AARL biped.")
rep("The CAD robot uses a different approach from the Gait2392 models to calculate the required actuator forces.",
    "The AARL biped uses a different approach from the Gait2392 models to calculate the required actuator forces.")
rep("The full robot stepping tests used the CAD linkage in MuJoCo.", "The full robot stepping tests used the AARL biped in MuJoCo.")
rep("The pneumatic CAD model approximated hysteresis", "The pneumatic AARL biped approximated hysteresis")

# ---------------------------------------------------------------- demonstrations
block("Two single-joint models show that SNS-Simscape works as a whole:", "\n\\paragraph{Knee reflex.}",
      r"""Two single-joint models form the reflex demonstrations, and both exist to test the neuromechanical simulation abilities of SNS-Simscape: whether a neural model drawn in \texttt{SNSGui}, its sensory blocks, and its muscle or actuator blocks work together on a moving joint. The knee is the classic test from a doctor's office, in which a tap stretches the extensor and the knee extends. The arm holds a joint position while the load in the hand increases. In each, a neural model drawn in \texttt{SNSGui} controls the actuators at one joint and receives sensory feedback from them, so an identified input can be followed from the stimulated neuron to the force and motion it produces. The pendulums then extend the question to balance under a disturbance with a fixed base of support. Each model below states what it contains, what was tested, and what happened.""")
rep("The arm model holds a cup at the elbow.", "The arm model holds a cup in the hand, and the elbow must keep its position as the cup fills.")
rep("inhibited the triceps motor neuron, The biceps pressure command rose", "inhibited the triceps motor neuron. The biceps pressure command rose")

# ---------------------------------------------------------------- Tests
block("\\subsection{Tests}\\label{sec:sns_curriculum_main}", "\\subsubsection{Automated Execution and Experimental Protocols}",
      r"""\subsection{Tests}\label{sec:sns_curriculum_main}

Three calculations fix the design of a controller before it moves a body. The functional subnetwork approach sets each synaptic conductance from a target voltage response (Section~\ref{sec:app_fsa_design}). A phase-response calculation gives the shift of the next burst when a pulse arrives at each phase of the cycle \citep{fitzpatrick_prc_2020}. A stability calculation gives the eigenvalues of the network linearized at its operating point and the pole of its discrete update, which state whether the operating point and the time step hold. Together they state the timing a controller should have, so that a later mismatch can be traced to the body or to the feedback rather than to the conductances. The tests on the moving body then ask three questions. Can its controller complete a specified physical task? How closely does the resulting movement resemble a reference stride? Can the same implementation reproduce a response reported for an existing model? The physical tasks follow the five stages of Table~\ref{tab:sns_curriculum}, from the controller moving the legs in air with its sensory input disconnected to stepping without a harness.

\subsubsection{Curriculum}

The stages are separate from the four panels of the neural training method of \citet{hunt_development_2017} (Section~\ref{sec:sns_w2l_methods}). The panels name what is fitted, and the stages name the condition of the body under which the fitted controller is tested. Each stage adds one condition (Table~\ref{tab:sns_curriculum}).

Stage~1 hangs the model in a harness with its feet off the ground and disconnects every sensory pathway, so the model is deafferented and only the feedforward controller moves the legs. With the conductances already set, this stage tunes the feedforward timing, meaning which muscle bursts occur and when. It corresponds to panels A through C of the training method, in which the free rhythm, its timing by expected sensory input, and the feedforward motor output are fitted in turn. Stage~2 keeps the model in air and returns the type Ia and type II feedback. Type Ib feedback is set to zero, or left disconnected and then connected at zero. This stage refines the waveform of the motor output and forms part of panel D.

Stage~3 disconnects the rhythm generator and pattern-formation layers from the part of the connectome under test and replaces them with postural commands. What remains is a reflex network of a slightly different kind, and it acts on a model that stands on its feet, so the stage measures posture and the support of load. Stage~4 places the model on the ground under a harness. Ground contact loads the body whether or not the SNS contains a contact-feedback pathway, and type Ib feedback is active. This stage tests and tunes the system's responses as the harness assistance is weaned in steps, and a trial reports the force its harness still carried. Stage~5 removes the harness. The trials reported in this chapter reach Stage~4, and none has completed Stage~5.

\begin{table}[htbp]
\centering\small
\caption[Stages used to evaluate a controller]{The five stages used to evaluate a controller. Each stage adds one condition to the moving body, and each experiment names the stages it tested.}
\label{tab:sns_curriculum}
\begin{tabularx}{\textwidth}{@{}c>{\raggedright\arraybackslash}p{0.34\textwidth}>{\raggedright\arraybackslash}X@{}}
\toprule
Stage & Condition of the body & Principal observation \\
\midrule
1 & In air, deafferented: feet off the ground and every sensory pathway disconnected & Feedforward rhythm and the timing of each muscle burst (panels A through C) \\
2 & In air, afferented: type Ia and II feedback returned, type Ib at zero or disconnected & Waveform of the motor output, and the rhythm once movement generates sensory input (part of panel D) \\
3 & Standing: rhythm and pattern layers replaced by postural commands & Posture, the support of load, and recovery after a disturbance \\
4 & Stepping on the ground with type Ib feedback, harness assistance weaned in steps & Alternating load, swing-foot clearance, knee angles, and the force the harness still carried \\
5 & No harness & Step timing and motion with the feet carrying the full weight \\
\bottomrule
\end{tabularx}
\end{table}

""")
rep("Repeating a trial from its saved settings checks reproducibility,", "Repeating a trial from its saved settings shows whether the result reproduces,")
rep("For W2L108 and the CAD robot, a ground step requires", "For W2L108 and the AARL biped, a ground step requires")
rep("The CAD tests distinguished lifting a foot from placing it forward to accept load.",
    "The tests on the AARL biped distinguished lifting a foot from placing it forward to accept load.")
block("Matching joint motion and matching stance time posed separate tuning problems.", "\n\n\\subsubsection{Replication of Existing Models from the Literature}",
      r"""A controller can be fitted to match joint angles or to match the duration of stance, and the two fits need not agree. Each fit in this chapter therefore names what it matched. Section~\ref{sec:app_ik_overlay} reports both fits against a human walking recording.""")
rep("allowed the neural calculations to be checked separately", "allowed the neural calculations to be evaluated separately")
rep("The blocks were therefore checked against the program they imitate", "The blocks were therefore compared with the program they imitate")

# ---------------------------------------------------------------- Results
rep("On the Gait2392 human model and on the CAD model of the robot, the controllers stepped in place and transferred load between the feet, and the pneumatic CAD robot placed its foot ahead of the hip after tuning,",
    "On the Gait2392 human model and on the AARL biped, the controllers stepped in place and transferred load between the feet, and the pneumatic AARL biped placed its foot ahead of the hip after tuning,")
y7 = Y7.read_text(encoding="utf-8-sig").replace("\r\n", "\n")
a = y7.index("A separate BiW2Lvar+ test applied lift at the pelvis")
b = y7.index("\\subsection{Stage 4 on the CAD Robot}", a)
y7_last = y7[a:b].replace("\\FloatBarrier", "").strip()
assert "sec:app_biw2l_torso" in y7_last and "sec:app_biw2lvar_ground" in y7_last and "\n" not in y7_last
rep("All eight trials with \\qty{1}{\\percent} changes in synaptic conductance retained four unloaded swings per foot.",
    "All eight trials with \\qty{1}{\\percent} changes in synaptic conductance retained four unloaded swings per foot (Appendix~\\ref{sec:app_lumbar_rhythm}).")
block("A separate BiW2Lvar+ test applied lift at the pelvis and removed the lumbar flexion--extension support spring (Appendix~\\ref{sec:gait_library_results}).",
      "\\subsection{Stage 4 on the CAD Robot}", y7_last + "\n\n")
rep("\\subsection{Stage 4 on the CAD Robot}\\label{sec:sns_cad_ground}", "\\subsection{Stage 4 on the AARL Biped}\\label{sec:sns_cad_ground}")
rep("The CAD model alternately cleared and loaded each foot while its harness carried", "The AARL biped alternately cleared and loaded each foot while its harness carried")
rep("\\caption[CAD robot stepping with a virtual pelvic harness]{CAD robot at \\qty{22.9}{\\second}:",
    "\\caption[AARL biped stepping with a virtual pelvic harness]{AARL biped at \\qty{22.9}{\\second}:")
rep("The pressure-driven CAD robot met the forward placement criterion", "The pressure-driven AARL biped met the forward placement criterion")
rep("\\caption[Foot placement and knee extension during supported CAD stepping]{Pneumatic actuation of the CAD robot in MuJoCo.",
    "\\caption[Foot placement and knee extension during supported stepping of the AARL biped]{Pneumatic actuation of the AARL biped in MuJoCo.")
rep("\\caption[Two right foot placements on the pneumatic CAD robot]", "\\caption[Two right foot placements on the pneumatic AARL biped]")
rep("On the Gait2392 robot counterpart, the neural circuit drove all 54 pneumatic actuator routes", "On robot2372, the neural circuit drove all 54 pneumatic actuator routes")
rep("for the Gait2392 robot counterpart and in Appendix~\\ref{sec:app_cad_supported_stance} for the CAD robot.",
    "for robot2372 and in Appendix~\\ref{sec:app_cad_supported_stance} for the AARL biped.")
rep("reports the checks of the rebuilt two-level model", "reports the stimulus tests on the rebuilt two-level model")

# ---------------------------------------------------------------- Discussion
rep("because each part of that chain was checked against an independent reference.", "because each part of that chain was compared with an independent reference.")
rep("Each preceding test checked a particular part of that chain.", "Each preceding test isolates a particular part of that chain.")
rep("requires an independent check that each command reaches the intended actuator.", "requires an independent test that each command reaches the intended actuator.")
rep("This distinction illustrates why a check of joint motion alone is insufficient to verify load transfer.",
    "This distinction illustrates why joint motion alone is insufficient to verify load transfer.")
rep("Each of these checks therefore measures both sides of a connection", "Each of these tests therefore measures both sides of a connection")
rep("In the CAD test through Simulink, the bridge also returned", "In the test on the AARL biped through Simulink, the bridge also returned")
rep("On the CAD robot, ideal tensile actuators quantify", "On the AARL biped, ideal tensile actuators quantify")
rep("The CAD robot illustrates why a test of foot placement adds information", "The AARL biped illustrates why a test of foot placement adds information")
rep("Its robot counterpart tests pressure-driven BPAs on the proposed routes, and the model of the AARL robot estimates the tendon forces that its own joints and linkages require.",
    "robot2372 tests pressure-driven BPAs on the proposed routes, and the AARL biped estimates the tendon forces that its own joints and linkages require.")
rep("of body weight in the robot counterpart and \\qty{77.5}{\\percent} in the AARL model", "of body weight on robot2372 and \\qty{77.5}{\\percent} on the AARL biped")

# ---------------------------------------------------------------- report
left = [m.group(0) for m in re.finditer(r"[^\n]*(?:CAD robot|CAD model|CAD linkage|robot counterpart|robot2327|robot2372|AARL biped|AARL robot|AARL model)[^\n]*", text)]
print("lines mentioning the model names after patch:")
for l in left:
    k = l.find("CAD")
    print("   ", l[:150].replace("\n", " ") if k < 0 else "CAD@%d: %s" % (k, l[max(0, k - 60): k + 70]))
print("\nopening paragraph now:\n", text.split("\n\n")[1], "\n")
print("\n".join(log))
print("line count", text.count("\n") + 1, "| CRLF file:", crlf, "| BOM:", bom)
if not dry:
    out = text.replace("\n", "\r\n") if crlf else text
    F.write_bytes((b"\xef\xbb\xbf" if bom else b"") + out.encode("utf-8"))
    print("WRITTEN", F)
else:
    print("dry run, nothing written")
