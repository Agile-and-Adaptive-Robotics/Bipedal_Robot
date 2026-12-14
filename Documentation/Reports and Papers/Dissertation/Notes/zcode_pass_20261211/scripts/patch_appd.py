"""Add the combined-controller results to Appendix D and point to them from Chapter 6.

    D:\\Anaconda\\python.exe patch_appd.py <figures folder>
"""
import shutil
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
D = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203")
APP = D / "chapters" / "95-AppendixD.tex"
CH6 = D / "chapters" / "60-sns.tex"
FIG = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Figures\95-AppendixD")
RES = Path(r"D:\temp\queue_20261211\results")

NEW = r'''\subsection{Timing Set Without Sensory Input, Sensory Strengths Found in Air, and Support Removed on the Ground}\label{sec:app_combined_design}

The BiW2Lvar+ controller was rebuilt in three steps so that each step changes one kind of input. In the first step every sensory synapse and the type-Ia inhibitory interneurons were disconnected, and a search changed only the synapses that carry timing from the rhythm cells to the pattern cells and from the pattern cells to the motor neurons. Its score was the difference between the onsets and offsets of six motor layers and those of the same muscle groups in the human reference at \qty{0.75}{\meter\per\second}. In the second step the timing was fixed, the body hung in air with its trunk held by the rig, and only the strengths of the sensory synapses were searched, now against the human joint angles over the cycle. In the third step the timing and the sensory strengths were fixed, the feet were placed on the ground, and the lift and the fore-aft tether of the pelvic harness were varied. Each timing search ran 300 trials and stopped when its score had not improved by \qty{3}{\percent} over the preceding 150 trials, and the sensory search ran 80 trials.

The best timing design gives the knee its two bursts of activity per cycle. The knee flexor motor neurons were active from \qtyrange{31}{74}{\percent} of the cycle and the knee extensor motor neurons from \qtyrange{0}{27}{\percent} and from \qtyrange{74}{100}{\percent}, against \qtyrange{37}{72}{\percent} and \qtyrange{0}{37}{\percent} with \qtyrange{72}{100}{\percent} in the human reference. The design gives the hip, knee, and ankle pattern cells a persistent-sodium current like that of the rhythm cells, so that each pattern layer keeps its own phase, and it adds one biarticular layer for the rectus femoris, fed by the hip-flexor and knee-extensor pattern cells, and one for the hamstrings, fed by the knee-flexor and hip-extensor pattern cells. The hip flexor motor neurons were active from \qtyrange{54}{100}{\percent} of the cycle, against \qtyrange{55}{81}{\percent} in the human reference. The hip extensor motor neurons began at \qty{8}{\percent} of the cycle instead of \qty{81}{\percent} of the one before, and no trial of either search removed that error.

On the body in air, the timing alone produced a knee swing of human size and timing (Table~\ref{tab:app_combined_air}). With the sensory synapses at their fitted strengths the hip reversed its order of motion and flexed most just after the start of the cycle instead of in late swing. Cutting one family of sensory synapses at a time placed the reversal in the outputs of the type-Ia and type-II inhibitory interneurons and in the timing-afferent ports of the walking controller. With the strengths found in air, the knee was most bent at \qty{71}{\percent} of the cycle in the model and in the human reference, the hip extended to \ang{-24} at \qty{48}{\percent} of the cycle against \ang{-20} at \qty{54}{\percent} in the human reference, and the hip range was \ang{61.5} against \ang{58}. Two differences remained. The hip was most flexed at \qty{16}{\percent} of the cycle rather than \qty{80}{\percent}, and the cycle lasted \qty{1.44}{\second} rather than \qty{1.72}{\second}. Figure~\ref{fig:app_combined_neural_air} shows the nerve signals of the two conditions.

\begin{table}[htbp]
\centering\small
\caption[BiW2Lvar+ in air with the timing design]{BiW2Lvar+ in air, right leg, against the human walking reference at \qty{0.75}{\meter\per\second}. Phase zero is the onset of the right extensor rhythm cell. Each model value is the mean of the three or four complete cycles after \qty{8}{\second}. Angles in degrees; hip flexion and knee bend are positive.}
\label{tab:app_combined_air}
\begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}X>{\raggedright\arraybackslash}p{2.5cm}>{\raggedright\arraybackslash}p{2.6cm}>{\raggedright\arraybackslash}p{2.6cm}>{\raggedright\arraybackslash}p{2.7cm}@{}}
\toprule
& Human reference & Base network, senses on & Design, senses off & Design, senses on, fitted strengths & Design, senses on, strengths found in air \\
\midrule
Hip at start of cycle & 33 & 2 & 49 & $-6$ & 13 \\
Hip most extended & $-20$ at \qty{54}{\percent} & $-17$ at \qty{23}{\percent} & $-24$ at \qty{41}{\percent} & $-25$ at \qty{91}{\percent} & $-24$ at \qty{48}{\percent} \\
Hip most flexed & 38 at \qty{80}{\percent} & 2 at \qty{0}{\percent} & 72 at \qty{74}{\percent} & 20 at \qty{17}{\percent} & 38 at \qty{16}{\percent} \\
Hip range & 58 & 19 & 96 & 45 & 62 \\
Knee bend at start of cycle & 12 & 63 & 2 & 2 & 2 \\
Knee most bent & 71 at \qty{71}{\percent} & 63 at \qty{0}{\percent} & 59 at \qty{58}{\percent} & 37 at \qty{65}{\percent} & 57 at \qty{71}{\percent} \\
Knee range & 65 & 61 & 57 & 35 & 55 \\
Cycle (s) & 1.72 & 1.76 & 1.79 & 1.75 & 1.44 \\
\bottomrule
\end{tabularx}
\end{table}

\begin{figure}[p]
\centering
\includegraphics[width=\textwidth]{app_combined_neural_air.pdf}
\caption[Nerve signals in air without and with sensory input]{Nerve signals of BiW2Lvar+ in air with the timing design, right leg, over \qty{4}{\second}. Left: every sensory synapse disconnected. Right: sensory synapses at the strengths found in air. \textbf{(A)} Rhythm cells. \textbf{(B)} Hip pattern cells. \textbf{(C)} Knee pattern cells. \textbf{(D)} to \textbf{(I)} Mean command to the hip flexor, hip extensor, knee extensor, knee flexor, ankle plantarflexor, and ankle dorsiflexor motor neurons. In the first three panels the solid line is the extensor cell of the pair and the dashed line the flexor cell.}
\label{fig:app_combined_neural_air}
\end{figure}

On the ground the same controller stepped with a straight knee and a long reach at touchdown. At touchdown the hip was \ang{31} flexed and the knee \ang{2} from straight, against \ang{33} and \ang{12} bent in the human reference, and the toe was \qty{511}{\milli\meter} ahead of the pelvis. The trunk did not hold. The fore-aft joint of the trunk has no spring, damper, or limit in this model, so only the erector spinae and the abdominal muscles act on it, and a rule on the trunk angle drives their posture inputs with its command capped at half strength. A burst of leg activity tipped the trunk at \qty{1.5}{\second}. The back muscles reached the cap and produced \qty{63}{\newton\meter} at \ang{15} forward while gravity pulled with \qty{35}{\newton\meter}, and their lever shortens as the trunk bends, from \qty{36}{\milli\meter} at \ang{15} forward to \qty{27}{\milli\meter} at \ang{31}. Beyond about \ang{60} forward no muscle torque recovers the trunk. Lowering the psoas drive left the trunk folding, and the larger of the two reductions also stopped the stepping. With the cap removed the trunk held \ang{10} forward in four trials of four.

Eight trials then tested whether the wiring of ground contact sets the step length (Table~\ref{tab:app_combined_ground}). In the network as built, heel contact of one foot excites the flexor rhythm cell of the other leg directly, with a conductance of \qty{6}{\micro\siemens}. Type Ib reaches the extensor rhythm and pattern cells through synapses of \qty{0.0019}{\micro\siemens} from each of 27 muscles, and at the motor neurons its inhibitory pathway, through the interneuron of its own muscle, is about 50 times stronger than its excitatory pathway. Cutting the contact synapse onto the rhythm cells, reducing it to one third, or doubling it changed the mean step by at most \qty{3}{\milli\meter}. Cutting the type Ia, II, and Ib synapses onto the rhythm and pattern layers, making the type-Ib synapses there inhibitory, and making the excitatory type-Ib pathway to the motor neurons 50 times stronger changed the mean step by at most \qty{3}{\milli\meter} or left the trial identical to its reference, and making the type-Ib synapses onto the rhythm and pattern cells 100 times stronger cost the left leg most of its swings. With every sensory synapse cut, the right leg still completed three swings. The small step therefore comes from the pelvis staying over the feet. The stance hip stayed between \ang{23} and \ang{44} flexed on the ground and never extended, although the same controller swung it from \ang{36} extended to \ang{48} flexed in air (Figure~\ref{fig:app_combined_overlay}).

\begin{table}[htbp]
\centering\small
\caption[BiW2Lvar+ on the ground with the timing design]{BiW2Lvar+ on the ground with the timing design, the sensory strengths found in air, and the trunk held by the trunk-angle rule at full strength. Every trial had the pelvic harness of the fourth training stage unless a row says otherwise. Swings are counted for the right and left leg, and the mean step is the distance between successive touchdowns of one foot. A trial fails the named gates of the evaluator.}
\label{tab:app_combined_ground}
\begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}Xrrrr>{\raggedright\arraybackslash}p{3.4cm}@{}}
\toprule
Trial & Swings R/L & Step (mm) & Travel (m) & Trunk (deg forward) & Gates failed \\
\midrule
Sensory wiring as built & 5/4 & 9 & 0.04 & 10 & measurement, movement \\
Heel-contact synapse onto the rhythm cells cut & 5/3 & 11 & 0.04 & 10 & measurement, movement \\
The same synapse at one third & 5/3 & 8 & 0.04 & 10 & measurement, movement \\
The same synapse doubled & 5/4 & 9 & 0.04 & 10 & measurement, movement \\
Type Ia, II, and Ib synapses onto the rhythm and pattern cells cut & 5/4 & 12 & 0.05 & 10 & measurement, movement \\
Type Ib onto the extensor rhythm and pattern cells made inhibitory & 5/4 & 9 & 0.04 & 10 & measurement, movement \\
The same synapses 100 times stronger & 5/1 & 17 & 0.05 & 11 & five gates \\
Excitatory type-Ib pathway to the motor neurons 50 times stronger & 5/4 & 9 & 0.04 & 10 & measurement, movement \\
Every sensory synapse cut & 3/0 & 16 & $-0.01$ & 18 & five gates \\
Tether at \qty{500}{\newton\per\meter} and \qty{20}{\newton\per\meter\per\second} & 5/4 & 33 & 0.13 & 10 & movement \\
Tether as above, lift removed, trunk rule at \ang{8} & 5/4 & 26 & 0.15 & 3 & measurement \\
\bottomrule
\end{tabularx}
\end{table}

\begin{figure}[p]
\centering
\includegraphics[width=\textwidth]{app_combined_overlay.pdf}
\caption[Joint angles over one cycle in air and on the ground]{Right hip and knee of BiW2Lvar+ with the timing design over one cycle, against a human walking reference at \qty{0.75}{\meter\per\second} (black). Phase zero is the onset of the right extensor rhythm cell. Each model curve is the mean of the complete cycles between \qty{4}{\second} and \qty{14}{\second}, and the band is their range. Cut: every sensory synapse disconnected. On: sensory synapses at the strengths found in air. No lift: on the ground with the lift under the torso removed. \textbf{(A)} Hip angle, flexion positive. \textbf{(B)} Knee bend. In air the knee follows the human reference once the sensory strengths are found. On the ground both joints stay near their touchdown positions because the pelvis does not travel over the planted foot.}
\label{fig:app_combined_overlay}
\end{figure}

The fore-aft tether of the pelvic harness holds the model in place. It is a spring of \qty{1500}{\newton\per\meter} and a damper of \qty{2000}{\newton\per\meter\per\second}. With the damper at \qty{20}{\newton\per\meter\per\second} and the spring at \qty{500}{\newton\per\meter}, the model travelled \qty{0.13}{\meter} in \qty{16}{\second} with a mean step of \qty{33}{\milli\meter}, and the trunk held. In the last trial the trunk-angle rule held the trunk within \ang{5} of upright and the lift under the torso was removed. The model completed five right and four left swings and travelled \qty{0.15}{\meter}, and the trial failed only the measurement gate of the evaluator. No trial of this design met the full evaluator. The trunk was held by that rule and the back muscles in every trial, and no trial ran without the tether.

\begin{figure}[p]
\centering
\includegraphics[width=\textwidth]{app_combined_neural_ground.pdf}
\caption[Nerve signals on the ground without and with sensory input]{Nerve signals of BiW2Lvar+ on the ground with the timing design, right leg, over \qty{4}{\second}, with the trunk held. Left: every sensory synapse disconnected. Right: sensory synapses at the strengths found in air. Panels as in Figure~\ref{fig:app_combined_neural_air}. The pattern cells keep their bursts in both conditions, which is why the step changes little when the sensory wiring changes.}
\label{fig:app_combined_neural_ground}
\end{figure}

The functional subnetwork approach was not rerun for this design: the timing came from the search and not from the conductance solver. A phase-response test on the network with its sensory input disconnected measured how a \qty{20}{\milli\second} pulse shifts the next onset of the rhythm. A pulse of \qty{1}{\nano\ampere} into the two rhythm cells shifted the next onset by at most \qty{1.2}{\percent} of the cycle, \qty{2}{\nano\ampere} by \qty{5.3}{\percent}, and \qty{4}{\nano\ampere} by \qty{9.5}{\percent}, and each shift appeared only near the two switching points of the rhythm. A pulse of up to \qty{4}{\nano\ampere} into a pattern pair never moved the rhythm. At \qty{4}{\nano\ampere} it removed one burst of the knee-extensor pattern cell, which locked to the rhythm again on the next cycle. The network as fitted and the timing design gave the same shifts.

'''

s = APP.read_bytes().decode("utf-8")
anchor = "\\subsection{Balance on Fixed-Base Inverted Pendulums}"
assert s.count(anchor) == 1 and "sec:app_combined_design" not in s
s = s.replace(anchor, NEW + anchor)
APP.write_bytes(s.encode("utf-8"))

c = CH6.read_bytes().decode("utf-8")
old = "Appendix~\\ref{sec:app_combined_design}"
if old not in c:
    key = "Appendix D holds the curriculum results for each model in Table"
    i = c.find(key)
    assert i > 0
    j = c.find("\n", i)
    line = c[i:j]
    assert line.rstrip().endswith(".")
    add = " Appendix~\\ref{sec:app_combined_design} reports a later pass on BiW2Lvar+ in which the timing was set with the sensory input disconnected, the sensory strengths were found in air, and the support was reduced on the ground."
    c = c[:j] + add + c[j:]
    CH6.write_bytes(c.encode("utf-8"))
    print("Chapter 6 pointer added at the paragraph that begins:", key)

ALT = {
    "app_combined_overlay": "Five columns of hip angle (top row) and knee bend (bottom row) over one cycle. A black curve is the human walking reference. Model curves: in air with sensory input cut the hip and knee swing widely; in air with sensory input on the knee follows the human curve and peaks at 71 percent of the cycle; on the ground, with sensory input cut or on and with the lift removed, both joints stay near their touchdown positions and the knee bends at most 27 degrees.",
    "app_combined_neural_air": "Nine rows of traces over four seconds, two columns: every sensory synapse disconnected (left) and sensory synapses at the strengths found in air (right). Rhythm cells alternate in both columns with a plateau near 6 millivolts. Pattern cells of the hip and knee alternate; with sensory input on the bursts are shorter and the knee pattern cells overlap more. The commands to the six motor layers follow the pattern cells.",
    "app_combined_neural_ground": "The same nine rows on the ground with the trunk held. The traces in the two columns are nearly the same: sensory input changes the rhythm and pattern bursts little on the ground.",
}
for stem, text in ALT.items():
    for ext in (".pdf", ".png"):
        shutil.copyfile(RES / (stem + ext), FIG / (stem + ext))
    (FIG / (stem + ".alt.txt")).write_text("Alt text: " + text + "\n", encoding="utf-8")
print("Appendix D subsection added; three figures and alt text copied to", FIG)
