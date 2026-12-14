"""Appendix D patch for the 11 December pass. Exact-match replacements (asserted once) and blocks between unique markers.
Before-copy: Dissertation\\Archive\\zcode_pass_20261211b_before\\95-AppendixD.tex

    D:\\Anaconda\\python.exe -I patch_appd.py [--dry]
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
DISS = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation")
F = DISS / "Draft_ZCode_20261203" / "chapters" / "95-AppendixD.tex"
Y7 = Path(r"C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec11_Dissertation_Y7\Source") / "chapters" / "95-AppendixD.tex"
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


def cut(start, end):
    """Remove and return the text from start (inclusive) to end (exclusive); both markers unique."""
    global text
    assert text.count(start) == 1, "start count %d: %r" % (text.count(start), start[:70])
    i = text.index(start)
    j = text.index(end, i + len(start))
    out = text[i:j]
    text = text[:i] + text[j:]
    log.append("cut  %s (%d chars)" % (start[:60].replace("\n", " "), len(out)))
    return out


def line_starting(block, prefix):
    hits = [l for l in block.split("\n") if l.startswith(prefix)]
    assert len(hits) == 1, (prefix, len(hits))
    return hits[0]


# ---------------------------------------------------------------- D.1.1 small-muscle sentence and damping pointer
rep("\\subsection{Repairs to the Converted Models}\n", "\\subsection{Repairs to the Converted Models}\\label{sec:app_repairs}\n")
rep("I disabled quadratus femoris, gemelli, and piriformis bilaterally. Their six entries remain in the 92-actuator model with zero force.",
    "I disabled quadratus femoris, gemelli, and piriformis bilaterally by setting their active and passive force scales to zero whenever the human model is loaded. "
    "Their six entries remain among the model's 92 actuators with zero force, which leaves 86 actuators that can develop force.")
rep("These tests support the implementation of linear viscous restraint.",
    "These tests support the implementation of linear viscous restraint. Section~\\ref{sec:app_force_cost} reports the separate experiments on muscle and joint damping.")

# ---------------------------------------------------------------- D.1.2 static optimization, active force, fourth-order term
rep("OpenSim static optimization assumes an inextensible tendon and scales active force capacity at the current muscle length and shortening speed by activation \\citep{opensim_static_optimization_docs,opensim_static_optimization_source}. The force-comparison script evaluates active force with the native MuJoCo and OpenSim equations using the same generic-model paths and muscle parameters.",
    "Static optimization is a tool of OpenSim. Given a recorded motion and its measured ground forces, it finds the smallest muscle activations that produce the joint torques of that motion at each time step. "
    "It assumes an inextensible tendon and scales active force capacity at the current muscle length and shortening speed by activation \\citep{opensim_static_optimization_docs,opensim_static_optimization_source}. "
    "I ran it on the subject-scaled model with the walking example supplied with OpenSim, from the script \\path{bsolve_ik.py}, which also solves the same problem in Python for the later experiments. "
    "The joint positions and speeds came from an inverse-kinematics solution of the recorded marker data, and the activations from the OpenSim run. "
    "Active force is compared because the activation sets it and because its equations differ between the two programs; passive force depends on length alone and enters the forward simulations separately. "
    "The force-comparison script evaluates active force with the native MuJoCo equations and with the OpenSim equations re-implemented in Python, using the same generic-model paths and muscle parameters.")
rep("\\caption[Active muscle force during the reference walk]{Active force of the right-side muscles on the converted MuJoCo paths, compared with OpenSim static optimization. Each pair of columns uses the indicated active-force equations at the same positions, speeds, and activations.}",
    "\\caption[Active muscle force during the reference walk]{Active force of the right-side muscles on the converted MuJoCo paths, compared with the active force that OpenSim static optimization produces. The MuJoCo columns use MuJoCo's native equations, and the OpenSim columns use the OpenSim active-force equations on the same converted paths, at the same positions, speeds, and activations.}")
rep("Omitting the fourth-order term in the rectus femoris patellar-guide calculation displaced the guide by up to \\qty{8.87}{\\milli\\meter} during the reference walk. I restored that term",
    "The converted model positions several path points at the knee, including the guide point where the rectus femoris tendon passes the patella, by fourth-order polynomials of the knee angle. "
    "An earlier version of this comparison omitted the fourth-order term of the rectus femoris polynomial, which displaced the guide by up to \\qty{8.87}{\\milli\\meter} during the reference walk. I restored that term")
rep("\\paragraph{Compliant-tendon alternative.}\nThe compliant-tendon implementation solves the Thelen fiber--tendon force balance",
    "\\subsubsection{Compliant-Tendon Muscle Model}\\label{sec:app_compliant_tendon_impl}\nMuJoCo's Hill-type muscle model uses a rigid-tendon approximation, whereas OpenSim uses a compliant tendon. "
    "The compliant-tendon implementation I created for MuJoCo solves the Thelen fiber--tendon force balance")
rep(" Halving the step approximately halved each error. In a separate Gait2392 standing trial, this implementation returned muscle force to the syn6 controller at each step. With lateral and rotational restraints active, the feet carried a mean vertical load of 1.024 times body weight. An independent run reproduced the trajectory.",
    " Halving the step approximately halved each error. Its cost in computation time is reported with the following comparisons.")

# ---------------------------------------------------------------- cut the old signals subsection and the old D.7 force subsection
sig = cut("\\subsection{Signals Between Neurons, Sensors, and Actuators}\\label{sec:app_signal_contracts}",
          "\\subsection{Calculating Synaptic Conductances for a Connectome}")
old7 = cut("\\subsection{Force and Joint-Resistance Comparisons}\\label{sec:app_force_cost}", "\x00never\x00") if "\x00never\x00" in text else None
if old7 is None:
    start = "\\subsection{Force and Joint-Resistance Comparisons}\\label{sec:app_force_cost}"
    assert text.count(start) == 1
    i = text.index(start)
    old7 = text[i:]
    text = text[:i].rstrip("\n") + "\n"
    log.append("cut  D.7 force and joint-resistance subsection (%d chars, to end of file)" % len(old7))

L_synpre = line_starting(sig, "Here $g_k$ is the conductance")
L_muscle = line_starting(sig, "The rigid-tendon biological-muscle block")
L_sens = line_starting(sig, "The knee and arm circuits each contain six sensory connections")
L_build = line_starting(sig, "The \\emph{Build} action")
L_block = line_starting(sig, "The block of the MathWorks MuJoCo--Simulink blockset")
L_runs = line_starting(sig, "The interface ran with two time-step arrangements.")
L_e1 = line_starting(sig, "The bridge returned a Simulink command")
eq = sig[sig.index("\\begin{equation}"): sig.index("\\end{equation}") + len("\\end{equation}")]
L_pneu1 = line_starting(sig, "A flexor--extensor test at one joint")
L_pneu2 = line_starting(sig, "To test sensitivity to loading history")
assert L_pneu1 and L_pneu2
k = L_sens.index("At the elbow, a normalized motor command")
sens_part, elbow_part = L_sens[:k].strip(), L_sens[k:]
k = L_runs.index("Three separate runs exercised the interface.")
timing_part, tests_part = L_runs[:k].strip(), L_runs[k:]

L_tendon = line_starting(old7, "The tendon timing test isolates")
L_damp = line_starting(old7, "Joint damping resists joint motion")
L_stop1 = line_starting(old7, "A nonlinear passive-joint model")
L_stop2 = line_starting(old7, "An isolated hinge tests the effect")

new = r"""\subsection{Force, Damping, and Joint-Resistance Comparisons}\label{sec:app_force_cost}

Each comparison below changes one mechanical quantity while the command stays fixed, so that the response measures that quantity alone.

\subsubsection{Force Commanded and Force Delivered}

A flexor--extensor test at one joint demonstrates how a neural command can drive a pneumatic muscle, and it distinguishes the force that the controller commands from the force that chamber pressure can deliver as the joint moves. The isolated two-actuator model inverts Equation~\ref{eq:force} using the requested actuator force, the BPA length implied by the current path geometry, and the series extension at the requested force. It limits the pressure command to the modeled supply and uses separate filling and venting time constants to update chamber pressure. The simulated pressure thus rises or falls toward a target, and the forward force calculation uses the updated pressure and solves for series extension at the current musculotendon length. Pressure therefore drives the force calculation even when the upstream command specifies force. This differs from the controller in Section~\ref{sec:app_cad_supported_stance}, which chooses how the body's actuators share a joint torque.

The static force law assigns one force to each pressure and contraction, so two trajectories that reach the same length and pressure from different prior loads produce the same force. To test sensitivity to loading history, I also increased or decreased the model force by up to \qty{8}{\percent} according to a filtered history of the velocity of the path. Its magnitude, time constant, and sign were trial assumptions, as were the fill and vent delays, and the model used no published hysteresis law. Identifying the force difference for these BPAs requires recording the length between the fittings, the chamber pressure, and the tension through load reversals. The sign of BPA velocity distinguishes shortening from lengthening under tension, and zero velocity identifies an isometric interval.

\subsubsection{Cost of a Compliant Tendon}

""" + L_tendon + r"""

\subsubsection{Joint Damping and Muscle Damping}

""" + L_damp + r"""

\subsubsection{Resistance at a Joint Limit}

""" + L_stop1 + "\n\n" + L_stop2 + r"""

\subsection{SNS-Simscape Blocks, Signals, and the MuJoCo--Simulink Interface}\label{sec:app_signal_contracts}

SNS-Simscape reproduces the neuron and synapse models of SNS-Toolbox as Simulink blocks, as closely as the block framework allows, so that a neural model can be drawn graphically, inspected connection by connection, and run with a mechanical model. This subsection describes those blocks, the signals they exchange, the editor that assembles them, and the interface that connects them to a MuJoCo body. Connecting the same circuit to different bodies requires a consistent definition of each signal and its units.

\subsubsection{Neuron and Synapse Blocks}

The neural blocks exchange conductance and reversal-potential terms. Membrane voltage, current, and conductance are represented in millivolts, nanoamperes, and microsiemens in both the graphical and programmatic implementations. The one-input SNS-Simscape synapse passes the pair $[g_k,\,g_kE_k]^{\mathsf T}$ to the postsynaptic neuron, which calculates
""" + eq + "\n" + L_synpre + r"""

\subsubsection{Sensory, Muscle, and Actuator Blocks}

The sensory blocks turn mechanical measurements into neural input, and the actuator blocks translate neural output into force. """ + sens_part + "\n\n" + L_muscle + "\n\n" + elbow_part + r"""

\subsubsection{Building a Network in the Graphical Editor}

""" + L_build + r"""

\subsubsection{The MuJoCo--Simulink Interface}

""" + L_block + "\n\n" + timing_part + r"""

\subsubsection{Interface Tests}

""" + tests_part + "\n\n" + L_e1 + "\n\n"

anchor = "\\subsection{Calculating Synaptic Conductances for a Connectome}"
assert text.count(anchor) == 1
text = text.replace(anchor, new + anchor)
log.append("rebuilt D.1: force/damping/joint-resistance comparisons moved up from D.7; SNS-Simscape subsection reordered with numbered subsubsections")

# edits inside the moved paragraphs (each phrase now occurs once)
rep("contact, state checks, and recording to memory", "contact, state limits, and recording to memory")
rep("The compliant trial's joint positions, excitations, activations, and muscle forces were reproduced in a fresh process. Appendix~\\ref{sec:muscle-models-compare} reports the force comparison with OpenSim under a prescribed change in muscle length.",
    "In it the compliant-tendon implementation of Section~\\ref{sec:app_compliant_tendon_impl} returned muscle force to the syn6 controller at each step, and with lateral and rotational restraints active the feet carried a mean vertical load of 1.024 times body weight. "
    "The compliant trial's joint positions, excitations, activations, and muscle forces were reproduced in a fresh process.")
rep("A separate check of the Gait2392 model confirmed that 13 joint damping values inherited from the MuJoCo defaults had to be explicitly assigned for the intended restraint coefficients to take effect.",
    "A separate test of the Gait2392 model confirmed that 13 joint damping values inherited from the MuJoCo defaults had to be explicitly assigned for the intended restraint coefficients to take effect, which is the repair described under viscous damping in Section~\\ref{sec:app_repairs}.")

# ---------------------------------------------------------------- harness section before its first use, and robot2372
assert "sec:app_harness" not in text
harness = r"""\subsection{Virtual Harness and Support}\label{sec:app_harness}

A virtual harness is the external support that the simulation applies to one segment of a model, the pelvis or the torso, in place of a physical frame. It has three parts that can be set independently. A prescribed lift carries a stated fraction of the model's weight. A spring and a damper adjust the vertical force according to the height and vertical speed of that segment, so they can add to the lift or replace it. Horizontal and rotational restraints keep the segment near a fixed position. Some trials also add a fore--aft tether, a spring and damper that oppose forward and backward motion of the pelvis (Section~\ref{sec:app_combined_design}). Raising the pelvis keeps the feet clear of the ground and isolates neural timing. Lowering it brings the feet into contact, so that changes in stance-foot load and swing-foot clearance can be measured.

The harness forces are recorded together with the force at each foot, which shows how the harness and the legs share the load. A trial therefore reports the prescribed lift and the measured total assistance separately, because the two differ. In one W2L replay the prescribed lift was removed, and the spring, damper, and position restraints together still supplied approximately \qty{16.75}{\percent} of the legacy \qty{411}{\newton} weight (Section~\ref{sec:app_supported_replays}). Where the harness attaches also matters. A force applied at the torso can exert a moment about the lumbar joint, whereas a force applied at the pelvis cannot (Section~\ref{sec:sns_discussion}).

"""
rep("\\subsection{Pressure-Driven Robot Counterpart}\\label{sec:app_robotbody_pressure}",
    harness + "\\subsection{Pressure-Driven robot2372 and the Survey Baseline}\\label{sec:app_robotbody_pressure}")
rep("To test how a pneumatic muscle moves the robot counterpart, I transferred the baseline and optimized actuator designs from the 27-site survey to both legs of the Gait2392 model (Tables~\\ref{tab:survey_dofs_sizes} and~\\ref{tab:capability_by_site}).",
    "To test how a pneumatic muscle moves the rerouted model, I transferred the baseline and the optimized actuator designs from the 27-site survey to both legs of the Gait2392 model (Tables~\\ref{tab:survey_dofs_sizes} and~\\ref{tab:capability_by_site}). The optimized designs are the actuator set of robot2372.")
rep("Those dimensions must be checked on the physical robot", "Those dimensions must be measured on the physical robot")
rep("With the optimized design from Table~\\ref{tab:survey_dofs_sizes}, the robot transferred weight between its feet",
    "With the optimized design from Table~\\ref{tab:survey_dofs_sizes}, robot2372 transferred weight between its feet")
rep("changed the path lengths in the robot counterpart, so", "changed the path lengths in the rerouted robot models, so")

# ---------------------------------------------------------------- D.4: definition moved up, title, numbers kept in one place
rep("\\section{Pelvic Harnesses, Applied Loads, and Pathway Interventions}\\label{sec:sns_controller_comparison}\n\n"
    "A virtual pelvic harness can carry body weight and restrain horizontal motion independently. In matched \\qty{16}{\\second} human-model stepping trials, replacing the four thigh-muscle force equations increased mean upward harness force from \\qty{48.85}{\\percent} to \\qty{50.00}{\\percent} of body weight. Root-mean-square horizontal force decreased from \\qty{115.6}{\\newton} to \\qty{113.7}{\\newton} over the same \\qtyrange{5}{13}{\\second} interval.\n\n",
    "\\section{Drive Reduction, Pathway Interventions, and Supported Stepping}\\label{sec:sns_controller_comparison}\n\n")
rep("compared with \\qty{48.85}{\\percent} in the native-muscle trial and \\qty{50.00}{\\percent} before retuning the four-muscle alternative.",
    "compared with \\qty{48.85}{\\percent} in the native-muscle trial and \\qty{50.00}{\\percent} before retuning the four-muscle alternative. "
    "In the same matched \\qty{16}{\\second} trials, root-mean-square horizontal harness force decreased from \\qty{115.6}{\\newton} to \\qty{113.7}{\\newton} over the \\qtyrange{5}{13}{\\second} interval.")

# ---------------------------------------------------------------- AARL biped naming in D.4
for old, new in [
    ("\\subsection{CAD Robot Foot Clearance with a Virtual Pelvic Harness}", "\\subsection{AARL Biped Foot Clearance with a Virtual Pelvic Harness}"),
    ("The CAD robot lifted each foot while", "The AARL biped lifted each foot while"),
    ("[CAD foot loading and clearance under a virtual pelvic harness]", "[AARL biped foot loading and clearance under a virtual pelvic harness]"),
    ("{CAD signals during", "{AARL biped signals during"),
    ("on rigid offsets outside the CAD surfaces", "on rigid offsets outside the surfaces of the computer-aided design model"),
    ("the CAD controller requested", "the controller of the AARL biped requested"),
    ("in the CAD implementation and vastus intermedius in the survey", "on the AARL biped and vastus intermedius in the survey"),
    ("The CAD route spanned", "The route on the AARL biped spanned"),
    ("with pressure-driven actuators on the CAD model was a separate", "with pressure-driven actuators on the AARL biped was a separate"),
    ("\\subsubsection{Pneumatic Actuation of the CAD Linkage}", "\\subsubsection{Pneumatic Actuation of the AARL Biped}"),
    ("differed in the simulated installation on the CAD model.", "differed in the simulated installation on the AARL biped."),
    ("\\caption[Number of BPAs on each side of the CAD model]{Number of individual BPAs per side in the optimized routes of the routing survey and in the CAD simulation.",
     "\\caption[Number of BPAs on each side of the AARL biped]{Number of individual BPAs per side in the optimized routes of the routing survey and in the simulation of the AARL biped."),
    ("vastus medialis in the CAD implementation.}", "vastus medialis on the AARL biped.}"),
    ("Optimized routes & CAD simulation", "Optimized routes & AARL biped simulation"),
    ("registered to the CAD links", "registered to the links of the AARL biped"),
    ("replay of the CAD knee motion", "replay of the AARL biped's knee motion"),
    ("on the CAD robot with ideal actuators", "on the AARL biped with ideal actuators"),
    ("Pressure-driven CAD stepping under the same pelvic support", "Pressure-driven stepping of the AARL biped under the same pelvic support"),
]:
    rep(old, new)

# ---------------------------------------------------------------- Table D.7 words
rep("Base network, senses on & Design, senses off & Design, senses on, fitted strengths & Design, senses on, strengths found in air",
    "Base network, afferented & Design, deafferented & Design, afferented, fitted strengths & Design, afferented, strengths found in air")

# ---------------------------------------------------------------- numbered subsubsections in the appendix
rep("\n\\value{secnumdepth}=2\\relax\n\\addtocontents{toc}{\\protect\\setcounter{tocdepth}{2}}\n", "\n")

# ---------------------------------------------------------------- port Codex's five BiW2Lvar+ sections
y7 = Y7.read_text(encoding="utf-8-sig").replace("\r\n", "\n")
a = y7.index("\\subsection{Physical Tests by Mechanical Model and Controller}")
b = y7.index("\\subsection{BiW2Lvar+ Coordination with the Feet Off the Ground}", a)
port = y7[a:b]
work_labels = set(re.findall(r"\\label\{([^}]+)\}", text))
clash = sorted(set(re.findall(r"\\label\{([^}]+)\}", port)) & work_labels)
assert not clash, clash
assert port.count("selected") == 4 and port.count("sec:app_cup_loading") == 1
port = port.replace("selected", "chosen").replace("sec:app_cup_loading", "sec:sns_cup_demo")
assert port.count("Gait2392 robot counterpart") == 1 and port.count("AARL CAD robot") == 1
port = port.replace("Gait2392 robot counterpart", "robot2372").replace("AARL CAD robot", "AARL biped")
anchor = "\\subsection{BiW2Lvar+ Coordination with the Feet Off the Ground}\\label{sec:app_biw2l_air}"
assert text.count(anchor) == 1 and port.count(anchor) == 0
text = text.replace(anchor, port.rstrip("\n") + "\n\n" + anchor)
log.append("ported five BiW2Lvar+ subsections and the model-test index table from Codex (%d chars)" % len(port))

# ---------------------------------------------------------------- report
print("\n".join(log))
print("\nCAD mentions left:")
for n, l in enumerate(text.split("\n"), 1):
    for m in re.finditer("CAD", l):
        print("  %4d| ...%s..." % (n, l[max(0, m.start() - 50): m.end() + 55]))
print("\nmodel-name mentions in the ported block:")
for l in port.split("\n"):
    if re.search(r"robot23|AARL|CAD|Stage", l):
        for m in re.finditer(r"robot23\d\d|AARL[^,.]{0,20}|CAD[^,.]{0,16}|Stage~?\d[^,.]{0,40}", l):
            print("   ...%s..." % l[max(0, m.start() - 45): m.end() + 45].replace("\n", " "))
heads = re.findall(r"^\\(?:sub)*section\{[^}]*\}", text, flags=re.M)
print("\nheadings now (%d):" % len(heads))
print(" | ".join(h.replace("\\subsection{", "").replace("\\subsubsection{", "").replace("\\section{", "").rstrip("}") for h in heads[:62]))
print("\nline count", text.count("\n") + 1, "| ends with newline:", text.endswith("\n"), "| last line:", text.rstrip("\n").split("\n")[-1][:80])
if not dry:
    F.write_bytes((b"\xef\xbb\xbf" if bom else b"") + (text.replace("\n", "\r\n") if crlf else text).encode("utf-8"))
    print("WRITTEN", F)
else:
    print("dry run, nothing written")
