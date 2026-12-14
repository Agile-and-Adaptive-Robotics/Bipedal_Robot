"""Port the remaining CAD robot pieces and apply Ben's ruling on Section 6.3.3.

    D:\\Anaconda\\python.exe patch_cad_port.py

Edits (each anchor must match exactly once):
  60-sns.tex        6.3.3 rebuilt: easy two-layer example first with the link to Deng and Rybak,
                    the W2L ground deletions, the Gait2392 stimuli, then the list of appendix parts.
                    Hysteresis pointer goes to the new pneumatic-actuation appendix part.
  95-AppendixD.tex  first pressure-driven test placed after the ideal-trial force requirement and no longer
                    read as "all 54 routes ideal"; new subsubsection on pneumatic actuation with the BPA count
                    table and the knee-torque replay figure (text and numbers from Codex's Y7 draft).
  70-overall.tex    one paragraph: two quantities to check on the assembled robot.
  80-conclusion.tex one paragraph on the CAD robot.
  02-abstract.tex   one sentence on the CAD robot.
  "held-out" -> "validation" in 60-sns.tex and 95-AppendixD.tex (Ben's term rule).
"""
import shutil
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
D = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation")
CH = D / "Draft_ZCode_20261203" / "chapters"
FIG = D / "Figures" / "95-AppendixD"
Y7FIG = Path(r"C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec11_Dissertation_Y7\Source\figs\95-AppendixD")
KEEP = D / "Notes" / "zcode_pass_20261211" / "scripts"


def load(name):
    return CH.joinpath(name).read_text(encoding="utf-8")


def save(name, text):
    CH.joinpath(name).write_text(text, encoding="utf-8")


def once(text, old, new):
    assert text.count(old) == 1, (text.count(old), old[:80])
    return text.replace(old, new)


# ---------- 60-sns.tex ----------
ch6 = load("60-sns.tex")
L = ch6.split("\n")
a = [i for i, x in enumerate(L) if x.startswith("\\subsection{Resetting and Non-Resetting Deletions}")]
b = [i for i, x in enumerate(L) if x.startswith("\\subsection{Computational Performance}")]
assert len(a) == 1 and len(b) == 1 and a[0] < b[0], (a, b)
old = L[a[0]:b[0]]
p_gait = [x for x in old if x.startswith("The Gait2392 stimulation test examined")]
p_w2l = [x for x in old if x.startswith("On level ground with a virtual pelvic harness, W2L heel strikes")]
p_rybak = [x for x in old if x.startswith("In the reduced Deng controller, loss of a motor burst")]
assert len(p_gait) == 1 and len(p_w2l) == 1 and len(p_rybak) == 1, (len(p_gait), len(p_w2l), len(p_rybak))
rybak = p_rybak[0]
k = rybak.index("The rebuilt two-level model")
w2l_periods = rybak[rybak.index("In a related test on the walker"):].replace("In a related test on the walker, W2L reproduced", "The W2L controller on the complete walker reproduced").replace("so the comparison establishes", "so that comparison establishes")
assert w2l_periods.endswith("(Appendix~\\ref{sec:app_layer_stimulus})."), w2l_periods[-60:]
lead = (
    "The easiest place to see a resetting deletion and a non-resetting deletion is the smallest two-layer controller. "
    "The reduced Deng controller drove one leg of the W2L walker, which was held above the ground with its sensory return disconnected, "
    "and a stimulus was applied to one of three neural populations (Table~\\ref{tab:layer_stimulus}). "
    "Stimulating the extensor rhythm generator suppressed two expected flexor bursts and shifted the later bursts of the rhythm generator and the motor neurons by 0.211 cycles. "
    "Later bursts that follow a new schedule identify a resetting deletion. "
    "Stimulating the hip pattern-formation population or inhibiting the flexor motor neuron suppressed the same expected bursts, and the later bursts resumed on the old schedule. "
    "Later bursts that keep the old schedule identify a non-resetting deletion, in which the motor output was interrupted without a reset of its underlying rhythm."
)
similarity = (
    "The reduced Deng circuit comes from the work of \\citet{deng_neuromechanical_2019}, and its two responses match those of the rebuilt two-level model of \\citet{rybak_modelling_2006}. "
    + rybak[k:rybak.index(" In a related test on the walker")] + " " + w2l_periods +
    " The duration of a stimulus also changed its classification, because a shorter pattern-formation pulse shifted the motor pattern without resetting the rhythm generator. "
    "A deletion therefore has to be classified from the timing of the bursts that follow it rather than from the interruption alone."
)
end_list = (
    "The remaining resetting and non-resetting tests are in Appendix~\\ref{app:simulation_verification}. "
    "Appendix~\\ref{sec:rybak_verification} reports the checks of the rebuilt two-level model, and Appendix~\\ref{sec:app_layer_stimulus} reports the stimulus strengths and durations of the reduced Deng controller, including the weaker stimuli that deleted no burst. "
    "Appendix~\\ref{sec:app_w2l_perturbations} compares the W2L pathway deletions with pushes during stepping under a pelvic harness, and Appendices~\\ref{sec:app_biw2l_stimulus} and~\\ref{sec:app_current_noise} report the phase-specific stimuli on BiW2Lvar+ and their repeats under neural noise. "
    "Appendix~\\ref{sec:app_dirusso_attempt} describes the reset of the controller of \\citet{dirusso_investigating_2023} by the first foot loading after swing, and Appendix~\\ref{sec:app_postural_pendulums} reports the recovery of the inverted pendulums after a push."
)
f0 = [i for i, x in enumerate(old) if x.startswith("\\begin{figure}")][0]
f1 = [i for i, x in enumerate(old) if x.startswith("\\end{figure}")][0]
figure = old[f0:f1 + 1]
new = [old[0], "", lead, "", similarity, "", p_w2l[0], ""] + figure + ["", p_gait[0], "", end_list, ""]
L = L[:a[0]] + new + L[b[0]:]
ch6 = "\n".join(L)
ch6 = once(ch6, "shortening and lengthening (Appendix~\\ref{sec:app_cad_supported_stance}).", "shortening and lengthening (Appendix~\\ref{sec:app_cad_pneumatic}).")

# ---------- 95-AppendixD.tex ----------
ap = load("95-AppendixD.tex")
old_first = (
    "Two knee extensors, one per side, were pressure-driven in a separate \\qty{8}{\\second} CAD standing trial. "
    "The motor neurons commanded pressure, and each actuator supplied force according to its pressure and length. "
    "The other 52 routes retained ideal actuators under engineering control. "
    "The two BPAs reached \\qty{442}{\\kPa}, and the harness carried \\qty{91.9}{\\percent} of body weight. "
    "The CAD stepping trial used ideal actuators on all 54 routes.\n\n"
)
ap = once(ap, old_first, "")
span_tail = "The larger BPA uses the manufacturer's curve, and both estimates depend on the installed span and on compliance.\n\n"
ap = once(ap, span_tail, span_tail + (
    "The first test with pressure-driven actuators on the CAD model was a separate \\qty{8}{\\second} standing trial in which two knee extensors, one per side, were BPAs. "
    "The motor neurons commanded pressure, and each actuator supplied force according to its pressure and length. "
    "The other 52 routes retained ideal actuators under engineering control. "
    "The two BPAs reached \\qty{442}{\\kPa}, and the harness carried \\qty{91.9}{\\percent} of body weight. "
    "The stepping trial above used ideal actuators on all 54 routes, and the trials reported next replaced every route with BPAs.\n\n"
))
bridge = "\\subsubsection{Closed-Loop Test Through the MuJoCo--Simulink Bridge}\\label{sec:app_cad_bridge}"
pneumatic = r"""\subsubsection{Pneumatic Actuation of the CAD Linkage}\label{sec:app_cad_pneumatic}
The pneumatic model used 72 BPAs at 27 sites on each side, and all BPAs at one site received the same pressure command (Table~\ref{tab:cad_bpa_counts}). The optimized routes of the routing survey required 69 BPAs per side, and three sites differed in the simulated installation on the CAD model. At the erector spinae, four parallel \qty{20}{\milli\meter} BPAs replaced the single \qty{40}{\milli\meter} BPA to increase the available tension at the lengths reached during the ideal motion. At the knee, the two redesigned pairs from Chapter~\ref{ch:torque} kept a combined count of four BPAs while dividing them between flexion and extension.

\begin{table}[!htb]
\centering\small
\caption[Number of BPAs on each side of the CAD model]{Number of individual BPAs per side in the optimized routes of the routing survey and in the CAD simulation. All BPAs at one site receive the same pressure command. The knee extensor site is named vastus intermedius in the survey and vastus medialis in the CAD implementation.}
\label{tab:cad_bpa_counts}
\begin{tabular}{@{}lrr@{}}
\toprule
Actuator site & Optimized routes & CAD simulation \\
\midrule
Erector spinae & 1 & 4 \\
Biceps femoris, short head & 3 & 2 \\
Knee extensor & 1 & 2 \\
Other 24 sites & 64 & 64 \\
\midrule
Total at 27 sites & 69 & 72 \\
\bottomrule
\end{tabular}
\end{table}

For the 50 spatial tendons driven directly by BPAs, motor-neuron output specified a requested tension, and an adapter converted that request to pressure from the BPA length, the number of BPAs in parallel, the pulley ratio, and the modeled series compliance. The free tendon length set how much of the BPA stroke remained at the longest route length reached in a trial, so increasing that length shortens the BPA at a fixed posture. Adding \qty{4.0}{\milli\meter} at the right medial gastrocnemius and \qty{1.5}{\milli\meter} at the left external oblique kept both BPAs within the range of the force model in the original trial. Both adjustments preserved the attachment locations. These assumed free tendon lengths require verification on the assembled robot.

The pressure command was limited to \qty{620}{\kPa}. Chamber pressure approached that command with assumed time constants of \qty{40}{\milli\second} for filling and \qty{60}{\milli\second} for venting, so the delivered force depended on the actual chamber pressure. A hysteresis approximation adjusted the isometric force by up to \qty{12}{\percent} according to recent BPA shortening or lengthening, with an assumed response time of \qty{80}{\milli\second}. Identifying these parameters for the physical actuators requires synchronized measurements of force, pressure, and changing BPA length.

\paragraph{Knee torque during prescribed motion.} Each of the four monoarticular knee sites used a pair of \qty{20}{\milli\meter} BPAs. The pressure--torque relationships for the optimized flexor and cam extensor (Section~\ref{sec:redesign_physical}) include the moment arm, transmission losses, and compliance. Expressing these moments about the anatomical knee coordinate, with flexion negative, allows the four-bar knee to use the optimized routes before the bracket and cam locations are registered to the CAD links.

Replaying the ideal knee motion showed how filling time limits extension torque (Figure~\ref{fig:cad_cam_transfer}). The four-bar constraint tangent gave the signed moment arm that converted requested tension to knee moment. At \qty{21.61}{\second} and \ang{10.22} of left knee flexion, the allocator requested \qty{39.86}{\newton\meter} and the motor neuron requested \qty{39.54}{\newton\meter} after its membrane response. The pair could supply \qty{61.18}{\newton\meter} at \qty{620}{\kPa}, but chamber pressure reached only \qty{454.3}{\kPa}, giving \qty{34.25}{\newton\meter}. Over 1,200 samples from \qty{16}{\second} to \qty{28}{\second}, the RMS moment errors were \qtylist{2.26;1.22}{\newton\meter} for the right and left flexors and \qtylist{4.22;4.30}{\newton\meter} for the right and left extensors, respectively.

\begin{figure}[!htb]
\centering
\includegraphics[width=\linewidth,height=0.42\textheight,keepaspectratio]{cad_cam_torque_replay.pdf}
\caption[Extensor torque and pressure during replay of the CAD knee motion]{Cam extensor pair during replay of the left knee motion. The upper panel compares requested torque, delivered torque, and capacity at \qty{620}{\kPa}. The lower panel compares target and chamber pressures. The vertical line marks \qty{21.61}{\second}.}
\label{fig:cad_cam_transfer}
\end{figure}

"""
ap = once(ap, bridge, pneumatic + bridge)

# ---------- 70-overall.tex ----------
ch7 = load("70-overall.tex")
L = ch7.split("\n")
i84 = [i for i, x in enumerate(L) if x.startswith("In the Gait2392 robot counterpart the feet alternately accepted load")]
assert len(i84) == 1, i84
cad7 = (
    "The pneumatic CAD model of the AARL robot identified two quantities that must be checked on the assembled robot before testing the controller. "
    "The first is the BPA length at each joint posture. "
    "Even with fixed attachment points, changing the free tendon length changes the force available at a given pressure. "
    "The second is the pressure reached during the time available to move the limb. "
    "When the pneumatic model replayed the knee motion recorded with ideal actuators, the predicted maximum extension torque exceeded the required moment, yet the pressure reached during filling supplied less torque than requested (Figure~\\ref{fig:cad_cam_transfer} in Appendix~\\ref{sec:app_cad_pneumatic}). "
    "Recording BPA length, pressure, tendon force, and knee angle during the same movement on the robot would distinguish an error in the installed length from a delay in pressurization."
)
L[i84[0]:i84[0]] = [cad7, ""]
ch7 = "\n".join(L)

# ---------- 80-conclusion.tex ----------
con = load("80-conclusion.tex")
L = con.split("\n")
i12 = [i for i, x in enumerate(L) if x.startswith("Chapter~\\ref{ch:sns} brings together")]
assert len(i12) == 1, i12
cadc = (
    "The CAD model of the AARL robot brought the neural controller, the BPA force model, and the optimized knee routes together in a test of supported stepping. "
    "The controller regulated 144 BPAs through 54 pressure commands. "
    "With the pelvic harness carrying \\qty{77.5}{\\percent} of body weight, each foot cleared the ground six times during the twelve scored swings. "
    "The advancing ankle met the forward placement criterion at eight touchdowns. "
    "The four remaining touchdowns show why alternating foot clearance alone does not establish forward progression."
)
L[i12[0] + 1:i12[0] + 1] = ["", cadc]
con = "\n".join(L)

# ---------- 02-abstract.tex ----------
abst = load("02-abstract.tex")
abst = once(abst, "Representative evaluations establish circuit responses, implementation agreement, and virtual-harness-assisted balance and walking behaviors.",
            "Representative evaluations establish circuit responses, implementation agreement, and virtual-harness-assisted balance and walking behaviors. "
            "On the CAD model of the AARL robot, 144 simulated BPAs produced alternating steps with a pelvic harness carrying \\qty{77.5}{\\percent} of body weight, "
            "and in eight of twelve swings the ankle came down ahead of both the hip on that side and the opposite ankle.")

# ---------- term rule ----------
for name, text in (("60-sns.tex", ch6), ("95-AppendixD.tex", ap)):
    hits = [i + 1 for i, x in enumerate(text.split("\n")) if "held-out" in x]
    print(name, "held-out lines before:", hits)
    text = text.replace("held-out", "validation")
    if name == "60-sns.tex":
        ch6 = text
    else:
        ap = text

# ---------- before-copies, then write ----------
for name, text in (("60-sns.tex", ch6), ("95-AppendixD.tex", ap), ("70-overall.tex", ch7), ("80-conclusion.tex", con), ("02-abstract.tex", abst)):
    keep = KEEP / name.replace(".tex", ".before_cad_port.tex")
    if not keep.exists():
        shutil.copyfile(CH / name, keep)
    save(name, text)
    print("written", name, len(text.split("\n")), "lines")
for ext in (".pdf", ".alt.txt"):
    shutil.copyfile(Y7FIG / ("cad_cam_torque_replay" + ext), FIG / ("cad_cam_torque_replay" + ext))
print("figure copied:", sorted(p.name for p in FIG.glob("cad_cam*")))
