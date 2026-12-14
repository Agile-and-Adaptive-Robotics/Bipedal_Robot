"""Move the results of the curriculum and of the pathway deletions from prose into tables.
Each replacement is keyed by a unique line prefix; the whole paragraph line is replaced.

    D:\\Anaconda\\python.exe -I patch_tables_results.py [--dry]
"""
import shutil
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\97-AppendixF.tex")
BEFORE = Path(r"D:\temp\zcode_pass_20261212\before_z46")
HDR = "> {\\raggedright\\arraybackslash}"
EDITS = []


def add(prefix, text):
    EDITS.append((prefix, text.strip("\n")))


add("Stage~1 isolated the intrinsic timing of the controller.", r"""
Stage~1 isolated the intrinsic timing of the controller, and Stage~2 restored the muscle afferents and their interneurons. In Stage~1, all sensory currents and all \num{1148} synaptic conductances entering or leaving the 92 Ia inhibitory interneurons were zero, and the reciprocal inhibition within the RG and PF layers remained active. In Stage~2, replaying the same recorded sensory inputs with and without a test pulse separated the response of the neural model from subsequent changes in body motion. Table~\ref{tab:app_curriculum_stages} lists the test and the result of each stage.
""")
add("Stage~2 restored the muscle afferents and their interneurons.", r"""
\begin{table}[!htbp]
\centering\small
\caption{Stages of the curriculum for the BiW2Lvar+ controller on the human model. Each pulse was applied at evenly spaced phases of the cycle. The limit on the change in torso orientation was \ang{15}.}
\label{tab:app_curriculum_stages}
\begin{tabularx}{\textwidth}{@{}c @@C0.31@@ @@C0.34@@X@{}}
\toprule
Stage & Active elements & Test & Result \\
\midrule
1 & Rhythm generator and pattern formation with their reciprocal inhibition; the 92 Ia inhibitory interneurons disconnected & \qty{1.5}{\nano\ampere} for \qty{80}{\milli\second} at the left extensor RG, at 24 phases & Greatest advance of the next burst \qty{173}{\milli\second} in a cycle of \qty{1.792}{\second}; interneuron voltages at zero through \num{8000} updates \\
 &  & Stepping with the feet clear & Five knee cycles on each side; change in torso orientation relative to the pelvis at most \ang{10.33} \\
2 & Muscle afferents and their interneurons restored & \qty{1.6}{\nano\ampere} for \qty{80}{\milli\second} at the left iliacus Ia input, at 24 phases & Next RG burst advanced by at most \qty{1.32}{\milli\second} \\
 &  & The same pulse at the left erector spinae Ia input, at eight phases & Left erector spinae MN raised by as much as \qty{0.173}{\milli\volt}; each left oblique MN lowered by about \qty{0.108}{\milli\volt}; no detectable shift of the next RG burst \\
 &  & Stepping with the feet clear & Five knee cycles on each side; change in torso orientation \ang{14.51} \\
3 & Standing &  & Torso tilt \ang{4.42}; sway \qty{36.5}{\milli\meter} \\
4 & Support at the pelvis &  & Five right and four left unloaded swings \\
\bottomrule
\end{tabularx}
\end{table}
""")
add("The controller completed five knee cycles on each side in each of the two tests with the feet clear.", r"""
Stage~3 was standing and Stage~4 added support at the pelvis. The same RG-to-PF and PF-to-MN conductances were used in Stage~4 as before.
""")
add("For the torso-supported comparison, the upward force varied with the motion of the pelvis", r"""
For the torso-supported comparison, the upward force varied with the motion of the pelvis and acted at the torso's center of mass. Its mean over \qtyrange{5}{13}{\second} was \qty{399.9}{\newton} on a model weighing \qty{768.8}{\newton}. Table~\ref{tab:app_torso_conductance} compares the original output conductances with a fourfold rotation conductance.
""")
add("The sensitivity tests changed the maximum conductance of the rhythmic input", r"""
The sensitivity tests changed the maximum conductance of the rhythmic input, the bending output, and the rotation output by \qty{1}{\percent} in each direction, one at a time. Two more tests increased one output conductance and decreased the other by the same fraction. Table~\ref{tab:app_torso_conductance} includes those eight trials.

\begin{table}[!htbp]
\centering\small
\caption{Stepping with torso support: original pattern-formation output conductances, a fourfold rotation conductance, and eight small conductance changes. Conductances are in microsiemens and moments in newton meters. In the eight trials the mean assistance ranged from \qtyrange{51.91}{52.01}{\percent} of body weight.}
\label{tab:app_torso_conductance}
\begin{tabularx}{\textwidth}{@{}X @@C0.17@@ r @@C0.24@@@{}}
\toprule
Condition & Rotation output conductance & Net axial moment, root mean square & Qualifying swings \\
\midrule
Original output conductances & original & \qty{0.42}{\newton\meter} & 4 per foot \\
Rotation conductance increased fourfold & \qty{0.07855}{\micro\siemens} & \qty{1.76}{\newton\meter} & 4 per foot \\
Eight trials with \qty{1}{\percent} changes, six one conductance at a time and two opposed & changed & --- & 4 per side, each preceded by a distinct loaded stance \\
\bottomrule
\end{tabularx}
\end{table}
""")
add("The constant-lift configuration met the movement, load-transfer, whole-foot clearance, knee, and frontal-plane criteria.", r"""
The constant-lift configuration met the movement, load-transfer, whole-foot clearance, knee, and frontal-plane criteria (Table~\ref{tab:app_torso_constant_lift} and Figure~\ref{fig:biw2l_torso_loading}). Increasing or decreasing swing amplitude, foot-placement gain, and limb feedback gain together by \qty{1}{\percent} retained bilateral clearance and completed the full trial. The two perturbed runs test a local change in three chosen parameters. An independent execution with the nominal settings reproduced every saved neural, mechanical, and trunk array exactly. This was supported stepping in place.

\begin{table}[!htbp]
\centering\small
\caption{Stepping with a constant lift of half the body weight at the torso. Results are from the swing-scoring interval \qtyrange{5}{13}{\second}. The changed gains are swing amplitude, foot-placement gain, and limb feedback gain. Torso inclination was calculated independently from the orientation of the torso.}
\label{tab:app_torso_constant_lift}
\setlength{\tabcolsep}{3pt}\begin{tabularx}{\textwidth}{@{}X @@C0.16@@ @@C0.17@@ @@C0.17@@@{}}
\toprule
Quantity & Nominal settings & Three gains raised \qty{1}{\percent} & Three gains lowered \qty{1}{\percent} \\
\midrule
Qualifying swings, right / left & 4 / 5 & 4 / 5 & 4 / 4 \\
Peak whole-foot height, right / left (\unit{\milli\meter}) & 56 / 52 & --- & --- \\
Mean vertical foot load, right / left (\si{\percent} of body weight) & 25.73 / 24.29 & --- & --- \\
Pelvic height (\unit{\meter}) & 0.883 to 0.919 & --- & --- \\
Torso inclination from world vertical, mean / peak (\si{\degree}) & 15.33 / 18.99 & --- & --- \\
Horizontal guide force, root mean square (\unit{\newton}) & 87.46 & --- & --- \\
Rotational guide moment, root mean square (\unit{\newton\meter}) & 110.59 & --- & --- \\
Forward motion of the pelvis (\unit{\milli\meter}) & 4.29 & --- & --- \\
Bilateral clearance and completion of the trial & criteria met & retained & retained \\
\bottomrule
\end{tabularx}
\end{table}
""")
add("The six trunk muscles developed opposing moments throughout the scored interval.", r"""
The six trunk muscles developed opposing moments throughout the scored interval (Table~\ref{tab:app_trunk_moments}). The external lift on the torso therefore contributed directly to the lumbar moment even though the back and oblique muscles were active.

\begin{table}[!htbp]
\centering\small
\caption{Tensions of the six trunk muscles, in newtons, and moments about the lumbar extension axis, in newton meters, during the constant-lift stepping trial. Positive moments extend. The modeled passive force in the six paths was zero.}
\label{tab:app_trunk_moments}
\begin{tabularx}{\textwidth}{@{}X r r r r@{}}
\toprule
Source & Right & Left & Mean moment & Root-mean-square moment \\
\midrule
Erector spinae & 97.76 & 79.72 & --- & --- \\
Internal oblique & 32.61 & 49.31 & --- & --- \\
External oblique & 48.98 & 38.85 & --- & --- \\
Six muscles, positive contributions to extension & --- & --- & $+7.59$ & --- \\
Six muscles, negative contributions & --- & --- & $-9.77$ & --- \\
Six muscles, signed sum & --- & --- & $-2.18$ & 4.86 \\
Local joint springs and dampers & --- & --- & $-0.39$ & 0.87 \\
Upward lift on the torso & --- & --- & $+20.89$ & --- \\
\bottomrule
\end{tabularx}
\end{table}
""")
add("The six trunk muscles remained enabled throughout the constant-lift stepping trial.", r"""
The six trunk muscles remained enabled throughout the constant-lift stepping trial. In a separate trial, their commands were switched off at \qty{6}{\second} to measure their contribution to posture under the same support. The two movements were identical before the intervention. Table~\ref{tab:app_trunk_intervention} compares the trials. The \ang{20} limit on torso inclination was a separately chosen test of upright posture. In the trial with recruitment enabled, the fifth left swing started at \qty{12.912}{\second} and had met the \qty{80}{\milli\second} duration requirement just before the scoring window ended; that endpoint affects the swing count. The six muscle commands stabilized the torso relative to the pelvis even though alternating loading continued.
""")
add("An alternative implementation recruited these same six muscles through the signed lumbar PF synapses.", r"""
An alternative implementation recruited these same six muscles through the signed lumbar PF synapses. With the limb controller, apparatus, and \qty{50}{\percent} lift unchanged, it met the registered stepping criteria but exceeded the separately chosen \ang{20} trunk-posture threshold (Table~\ref{tab:app_trunk_intervention}). A fresh run reproduced its swing counts.

\begin{table}[!htbp]
\centering\small
\caption{Stepping with half-weight support at the torso when the six trunk-muscle commands were kept, switched off at \qty{6}{\second}, or replaced by recruitment through the signed lumbar PF synapses. Ranges are peak to peak over \qtyrange{6.2}{13}{\second}.}
\label{tab:app_trunk_intervention}
\setlength{\tabcolsep}{3pt}\begin{tabularx}{\textwidth}{@{}X @@C0.24@@ @@C0.26@@ @@C0.20@@@{}}
\toprule
Quantity & Commands kept & Commands off from \qty{6}{\second} & Recruitment through the PF synapses \\
\midrule
Qualifying swings, right / left & 4 / 5 & 4 / 4 & 4 / 5 \\
Qualifying loading onsets per side & 4 & 4 & --- \\
Torso inclination in the scored interval (\si{\degree}) & inside the \ang{20} limit & first above \ang{20} at \qty{10.282}{\second}; peak \ang{21.24} & mean \ang{20.96}; peak \ang{39.05} \\
Lumbar flexion--extension range (\si{\degree}) & \ang{3.88} & \ang{12.05} & --- \\
Lateral bending range (\si{\degree}) & \ang{2.54} & \ang{18.00} & --- \\
Axial rotation range (\si{\degree}) & \ang{0.86} & \ang{2.30} & --- \\
Repeat & --- & identical before the intervention & swing counts reproduced \\
\bottomrule
\end{tabularx}
\end{table}
""")
add("A separate standing experiment tested whether six lumbar PF pathways could resist a brief disturbance.", r"""
A separate standing experiment tested whether six lumbar PF pathways could resist a brief disturbance. Their gain was chosen in unperturbed standing before applying the test push. The same \qty{40}{\newton} posterior force acted at the torso for \qty{100}{\milli\second} with the pathways enabled and disabled, and each response was compared with a no-push execution under its own controller settings (Table~\ref{tab:app_trunk_push}). The result concerns the change in posture caused by the push (Figure~\ref{fig:app_trunk_pulse}).

\begin{table}[!htbp]
\centering\small
\caption{Standing response to the push with the six lumbar PF pathways enabled and disabled, in degrees. Each deflection is measured from the trial's own no-push baseline. All four trials stayed upright with \qty{50.06}{\percent} of the human model's weight supplied at the torso.}
\label{tab:app_trunk_push}
\begin{tabularx}{\textwidth}{@{}X cc@{}}
\toprule
Quantity & Pathways enabled & Pathways disabled \\
\midrule
Torso inclination before the push & \ang{9.46} & \ang{1.99} \\
Peak sagittal deflection of the torso & \ang{2.71} & \ang{3.69} \\
Peak lumbar deflection & \ang{1.60} & \ang{2.51} \\
\bottomrule
\end{tabularx}
\end{table}
""")
add("The prescribed lift at the pelvis was \\qty{35}{\\percent} of body weight.", r"""
The prescribed lift at the pelvis was \qty{35}{\percent} of body weight, and the spring and damper of the restraint supplied more as the pelvis moved. Table~\ref{tab:app_pelvic_support} lists the loads, swing counts, and trunk recruitment of the trial (Figure~\ref{fig:app_pelvic_load}).

\begin{table}[!htbp]
\centering\small
\caption{Stepping with support at the pelvis. Loads and swings are from the swing-scoring interval \qtyrange{5}{13}{\second}.}
\label{tab:app_pelvic_support}
\begin{tabularx}{\textwidth}{@{}X l@{}}
\toprule
Quantity & Value \\
\midrule
Prescribed lift at the pelvis & \qty{35}{\si{\percent}} of body weight \\
Additional vertical force of the restraint, from \qty{5}{\second} to the end of the trial, mean & \qty{3.2}{\si{\percent}} of body weight \\
Mean vertical load, right / left & \qtylist{29.8;31.7}{\si{\percent}} of body weight \\
Qualifying swings, right / left & 5 / 4 \\
Erector spinae activation, mean of both sides & about \qty{20}{\si{\percent}} \\
Oblique activation, mean & about \qty{7}{\si{\percent}} \\
Lumbar extension moment from the six muscles, mean & \qty{13.8}{\newton\meter} \\
Independent repeats & two; both reproduced the swing counts \\
Small parameter changes that retained the movement and swing criteria & 11 of 12 \\
\bottomrule
\end{tabularx}
\end{table}
""")
add("The model remained nearly in place and took longer to complete a stride than Subject01", r"""
The model remained nearly in place and took longer to complete a stride than Subject01 (Figure~\ref{fig:app_pelvic_kin}). Table~\ref{tab:app_pelvic_kinematics} compares the two.

\begin{table}[!htbp]
\centering\small
\caption{Strides of the pelvic-support trial and of the Subject01 recording.}
\label{tab:app_pelvic_kinematics}
\setlength{\tabcolsep}{3pt}\begin{tabularx}{\textwidth}{@{}X @@C0.38@@ @@C0.32@@@{}}
\toprule
Quantity & Model & Subject01 \\
\midrule
Advance of the pelvis & \qty{43}{\milli\meter} & --- \\
Duration of a stride & \qty{1.703}{\second}, mean of four right strides & \qty{1.233}{\second} \\
Loading of the left foot within the stride & \qty{32.7}{\si{\percent}} in the first stride; \qtyrange{47.0}{63.4}{\si{\percent}} in the other three & --- \\
Stance as a share of the cycle, both legs & \qtyrange{78.0}{79.3}{\si{\percent}} & \qtyrange{65.9}{66.5}{\si{\percent}} \\
Hip & about \ang{17} of extension in midstance and about \ang{18} of flexion before the next loading & mean curve differs from the model's by about \ang{10} root mean square \\
Knee at loading & flexed \ang{30} to \ang{68} & within \ang{3} of straight \\
Ankle & dorsiflexed through the part of stance in which the reference ankle plantarflexed & plantarflexed in that part of stance \\
\bottomrule
\end{tabularx}
\end{table}
""")
add("A brief excitatory pulse to the hip-flexor PF changed iliacus MN voltage when the PF was active.", r"""
A brief excitatory pulse to the hip-flexor PF changed iliacus MN voltage when the PF was active. The same pulse during the silent phase left the PF below the threshold for synaptic transmission. To trace that dependence on phase, I applied separate \qty{2}{\nano\ampere}, \qty{100}{\milli\second} pulses to the right RG-F, hip-flexor PF, or iliacus MN, and a \qty{-2}{\nano\ampere} control pulse to the right PF. I measured the maximum absolute difference from the matched baseline over $7.10\leq t<10.50$\,s for silent-phase stimulation and $7.65\leq t<11.05$\,s for active-phase stimulation; each \qty{3.4}{\second} response window begins at pulse onset. Pre-pulse neural trajectories agreed exactly. Table~\ref{tab:app_pf_phase_pulse} gives the responses. The difference in later RG-F voltage includes the response transmitted through the coupled neural and mechanical system.

\begin{table}[!htbp]
\centering\small
\caption{Response to a \qty{2}{\nano\ampere}, \qty{100}{\milli\second} pulse at the right hip-flexor PF or the right iliacus MN. The outgoing ramp of the PF synapse opens at \qty{0}{\milli\volt} and saturates at \qty{5}{\milli\volt}. Each entry is the largest departure from the matched baseline in the response window.}
\label{tab:app_pf_phase_pulse}
\begin{tabularx}{\textwidth}{@{}l l @@C0.24@@ r r@{}}
\toprule
Pulse at & Phase of the PF & PF voltage & Iliacus MN voltage & Later RG-F voltage \\
\midrule
Hip-flexor PF & silent & reached \qty{-3.039}{\milli\volt} & below \qty{2e-8}{\milli\volt} & --- \\
Hip-flexor PF & active & up to \qty{1.14}{\milli\volt} & \qty{0.16}{\milli\volt} & --- \\
Iliacus MN & active & --- & \qty{1.79}{\milli\volt} & \qty{7.46}{\milli\volt} \\
\bottomrule
\end{tabularx}
\end{table}
""")
add("The W2L walker advanced with median heel-strike phase near half a cycle under the virtual pelvic harness.", r"""
The W2L walker advanced with median heel-strike phase near half a cycle under the virtual pelvic harness. This replay prescribed constant upward lift of \qty{70}{\percent} of body weight, in addition to the harness spring and damper, and included the \qty{40}{\newton} forward pulse at $8\leq t<8.15$\,s. After I corrected how the evaluator delivered the saved pathway gains, four independent \qty{30}{\second} replays produced identical trajectories. This W2L configuration has 96 neurons. The connection matrix in Figure~\ref{fig:app_circuit_full} and the conductances in Figure~\ref{fig:app_circuit_core} identify the pathways changed in Section~\ref{sec:app_w2l_perturbations}. For example, heel input reaches the opposite flexor RG, and commissural interneurons connect the left and right rhythm generators. Table~\ref{tab:app_w2l_deletions} gives its heel strikes and progression. A separate speed fit used $8\leq t<30$\,s and gave \qty{0.0918}{\meter\per\second}. All twelve independent \qty{1}{\percent} parameter perturbations passed the heel-strike and progression criteria with the harness in place.
""")
add("Half-cycle spacing separated the intact and Ib-only trials from the combined deletion even though the walker advanced in all three.", r"""
Half-cycle spacing separated the intact and Ib-only trials from the combined deletion even though the walker advanced in all three (Table~\ref{tab:app_w2l_deletions}). I counted primary heel strikes over $4.5\leq t<30$\,s from rising crossings above \qty{20}{\newton}, accepting successive strikes on the same side only when they were more than \qty{0.45}{\second} apart. Median phase locates a left strike between two successive right strikes. Repeat simulations reproduced the trajectories in each condition.
""")
add("Mild and strong drive reductions, reversal to a \\qty{40}{\\newton} backward push", r"""
Table~\ref{tab:app_w2l_deletions} also lists the interventions that kept the heel-strike and progression criteria. Heel-strike phase, progression, and continuing joint flexion and extension distinguished interventions that a count of moving limbs alone would group together.

\begin{table}[!htbp]
\centering\small
\caption{Pathway interventions during W2L stepping with the pelvic harness. Except for the first row, the lift was \qty{25}{\percent} of body weight and every trial included the \qty{40}{\newton} forward push. The historical criterion required a finite trial without a fall, at least six strikes per side, median phase in $[0.35,0.65]$, and forward displacement greater than \qty{0.05}{\meter}. Strikes were counted over $4.5\leq t<30$\,s.}
\label{tab:app_w2l_deletions}
\begin{tabularx}{\textwidth}{@{}X r r c r @@C0.20@@@{}}
\toprule
Intervention & Left strikes & Right strikes & Median phase & Displacement (\unit{\meter}) & Criterion \\
\midrule
None, lift \qty{70}{\percent} (Section~\ref{sec:app_supported_replays}) & 28 & 21 & 0.496 & 2.246 & met \\
None, lift \qty{25}{\percent} & 34 & 22 & 0.498 & 2.239 & met \\
Group Ib inputs removed & 19 & 20 & 0.494 & 2.302 & met \\
Contact feedback and the other tested sensory projections removed together & 20 & 31 & 0.223 & 1.996 & failed the median-phase criterion \\
Mild and strong reductions of drive & --- & --- & --- & --- & met \\
Reversal to a \qty{40}{\newton} backward push & --- & --- & --- & --- & met \\
Individual removal of the Ia, Ib, crossed-heel, and heel-cascade pathways & --- & --- & --- & --- & met \\
Removal of the Renshaw pathway & --- & --- & --- & 0.081 & met \\
Removal of the commissural pathway & --- & --- & --- & --- & failed bilateral stepping \\
\bottomrule
\end{tabularx}
\end{table}
""")

b = P.read_bytes()
bom = b.startswith(b"\xef\xbb\xbf")
t = b.decode("utf-8")
if bom:
    t = t[1:]
crlf = "\r\n" in t
t = t.replace("\r\n", "\n")
lines = t.split("\n")
for prefix, text in EDITS:
    text = text.replace("@@C0.31@@", HDR + "p{0.31\\textwidth}").replace("@@C0.34@@", HDR + "p{0.34\\textwidth}") \
               .replace("@@C0.27@@", HDR + "p{0.27\\textwidth}").replace("@@C0.24@@", HDR + "p{0.24\\textwidth}") \
               .replace("@@C0.38@@", HDR + "p{0.38\\textwidth}").replace("@@C0.32@@", HDR + "p{0.32\\textwidth}") \
               .replace("@@C0.20@@", HDR + "p{0.20\\textwidth}")
    hits = [i for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits) == 1, "prefix found %d times: %s" % (len(hits), prefix[:60])
    lines[hits[0]] = text
    print("replaced line %d: %s" % (hits[0] + 1, prefix[:60]))
if "--dry" in sys.argv:
    print("dry run")
    sys.exit(0)
BEFORE.mkdir(parents=True, exist_ok=True)
if not (BEFORE / P.name).exists():
    shutil.copy2(P, BEFORE / P.name)
out = "\n".join(lines)
if crlf:
    out = out.replace("\n", "\r\n")
data = out.encode("utf-8")
if bom:
    data = b"\xef\xbb\xbf" + data
P.write_bytes(data)
print("written")
