# Figure requests for Codex, 12 December 2026

ZCode's part is prose and code; these figures need drawing. Each request states what the figure must show, where the data are, and where the file goes. Figure rules of the dissertation: Tol palette from `Code\Matlab\Colors.m`, Arial, 10 pt smallest text, color-blind-safe markers and line styles (never color or dash alone), one alt-text file per figure, no dates in the artwork or captions, undated file names.

## 1. Reflex circuit with spindles and interneurons (highest priority)

Why: Ben's annotation. The pictured knee and arm circuit has six cells and is "missing spindles and interneurons". The repaired circuit has 14 cells and 16 synapses.

Show, for one joint with two antagonist muscles (extensor and flexor; the arm version says biceps and triceps):
- Per muscle: the muscle block, a Ia spindle (length and velocity), a type II spindle (length only), a Ib tendon organ (force).
- Per side: motor neuron, Ia interneuron, type II excitatory interneuron, type II inhibitory interneuron.
- Connections: Ia to own motor neuron and to the Ia interneuron; Ia interneuron to the antagonist motor neuron (inhibitory); type II to the type II excitatory interneuron (to own motor neuron) and to the type II inhibitory interneuron (to the antagonist motor neuron, inhibitory); Ib to the own motor neuron (inhibitory); tonic drive into each motor neuron; motor neuron to the muscle.
- The pulse input into the extensor Ia cell (knee version).
- Open triangles for excitation, filled circles for inhibition, as in the existing connectome figures.

Sources: `Notes\zcode_pass_20261212\REFLEX_DEMO_REPAIR_20261212.md`; models `Code\Matlab\SNS_Simscape\demos\KneeReflexHuman_Interneurons.slx` and `ArmReflexGUI_Interneurons.slx`; wiring in `reflex_dirusso_network.m`.

Target: `Figures\60-sns\` (it replaces the content of the current reflex circuit figure) and a second copy sized for `Figures\97-AppendixF\`. Keep the old figure in the chapter's Deprecated folder.

## 2. Connectomes for the neuron appendix (Appendix D) and the results appendix (Appendix F)

Why: Ben: "There are parts of Appendices B and D where we should have connectomes visualized and do not have it." In the current file names those are Appendix D (95-AppendixD.tex) and Appendix F (97-AppendixF.tex).

Needed:
a. The 14-cell reflex circuit of request 1, in the matrix style of the existing W2L connectome.
b. Connectomes of the controllers whose pathways the results appendix deletes or stimulates: the W2L 96-cell configuration exists (`Figures\95-AppendixD\w2l_connectome_current.pdf`, `w2l_conductances_current.pdf`); missing are the BiW2Lvar+ configuration used in Sections F.2.3 to F.2.9 and the three controllers of Section F.3 (s3k, w2lvar, syn6), at population level.
c. For Section F.3, a diagram of the four sensory pools of Table F.31 (Ia, II, Ib to the own motor neuron pool; Ia interneurons to the antagonist pools).

Data: compiled networks from `Code\MuJoCo_SNS\spinal\` builders (the censuses are in Table F.32: s3k 410/376/1186, w2lvar 888/382/7866, syn6 794/382/3033). Ask ZCode for an export script if a JSON of each compiled network is needed; ZCode will write the exporter, Codex draws.

Target: `Figures\95-AppendixD\` for the reflex circuit matrix; `Figures\97-AppendixF\` for the controller connectomes.

## 3. OpenSim path points at the knee

Why: annotation 12: "explain OpenSim wrapping, via, and moving path points, with a picture."

Show: one muscle path from pelvis to tibia across the knee with (a) a wrapping surface contact, (b) a via point fixed in the parent body, (c) a moving point whose location follows a polynomial in the knee angle; and, beside it, the MuJoCo equivalent (fixed body points, a helper slide joint with an equality coupling). Labels name each point type in words.

Data: `Documentation\Reports and Papers\Dissertation\Notes\zcode_pass_20261212\FINDINGS.md` and `tools\quad_paths.py` output for the quadriceps paths; Table E.2 (knee moment arms) for the consequence.

Target: `Figures\96-AppendixE\`, beside Section E.1.3 "Moving Path Points at the Knee".

## 4. Optional: compliant-tendon force traces

Three sinusoidal stretch cases of Table E.3 (force 42 to 63 N, 268 to 353 N, 261 to 339 N), rigid against compliant model, with the root-mean-square error of 0.044, 0.182, and 0.168 N. Data: `D:\temp\zcode_pass_20261212\` tendon case arrays (ZCode supplies the export). Target: `Figures\96-AppendixE\`.
