"""Write the per-directive check file for the final pass, with line numbers looked up from the current chapters.

    D:\\Anaconda\\python.exe write_compliance.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
D = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation")
CH = D / "Draft_ZCode_20261203" / "chapters"
N = D / "Notes" / "zcode_pass_20261211"
F = {n: CH.joinpath(n).read_text(encoding="utf-8").split("\n") for n in ("60-sns.tex", "95-AppendixD.tex", "70-overall.tex", "80-conclusion.tex", "02-abstract.tex")}
SHORT = {"60-sns.tex": "6", "95-AppendixD.tex": "D", "70-overall.tex": "7", "80-conclusion.tex": "8", "02-abstract.tex": "A"}


def ln(name, needle):
    hits = [i + 1 for i, x in enumerate(F[name]) if needle in x]
    assert len(hits) >= 1, (name, needle)
    return f"{SHORT[name]}:{hits[0]}"


K = {}
A = {
    "h631": ("60-sns.tex", "\\subsection{Stage 4 on the BiW2Lvar+ Human Model}"),
    "h632": ("60-sns.tex", "\\subsection{Stage 4 on the CAD Robot}"),
    "end632": ("60-sns.tex", "holds the curriculum results for each model in Table"),
    "h633": ("60-sns.tex", "\\subsection{Resetting and Non-Resetting Deletions}"),
    "lead": ("60-sns.tex", "The easiest place to see a resetting deletion"),
    "sim": ("60-sns.tex", "comes from the work of"),
    "w2l": ("60-sns.tex", "On level ground with a virtual pelvic harness, W2L heel strikes"),
    "gait": ("60-sns.tex", "The Gait2392 stimulation test examined"),
    "end633": ("60-sns.tex", "The remaining resetting and non-resetting tests are in Appendix"),
    "h634": ("60-sns.tex", "\\subsection{Computational Performance}"),
    "perf": ("60-sns.tex", "Tendon compliance increased the time required"),
    "d1h": ("60-sns.tex", "Force, Damping, and Stiffness Models"),
    "d1damp": ("60-sns.tex", "Damping enters the coupled model"),
    "d1a": ("60-sns.tex", "The ideal tension actuator applies a requested tensile force"),
    "d1hyst": ("60-sns.tex", "approximated hysteresis by adjusting that force"),
    "d2topic": ("60-sns.tex", "Each test couples an automated protocol to a score"),
    "d2own": ("60-sns.tex", "benchmarks of my own choosing"),
    "d2lib": ("60-sns.tex", "A reference database of gaits supplies"),
    "d3h": ("60-sns.tex", "Replication of Existing Models from the Literature"),
    "d3val": ("60-sns.tex", "validates the tools in part"),
    "d3deng": ("60-sns.tex", "fourteen-neuron copy of the circuit"),
    "d3exact": ("60-sns.tex", "should reproduce it exactly"),
    "d3anim": ("60-sns.tex", "Rebuilding an AnimatLab walker in MuJoCo"),
    "d3demo": ("60-sns.tex", "I rebuilt two of the tutorial circuits"),
    "h641": ("60-sns.tex", "\\subsection{Validation of Tools}"),
    "s641a": ("60-sns.tex", "The supported stepping experiments of Sections"),
    "s641b": ("60-sns.tex", "Confidence in SNS-Simscape itself rests"),
    "h642": ("60-sns.tex", "\\subsection{Transferring Between Models}"),
    "h643": ("60-sns.tex", "\\subsection{Modifying Sensory and Mechanical Support}"),
    "s643": ("60-sns.tex", "A change to the sensory pathways, the neural drive, or the mechanical support"),
    "h644": ("60-sns.tex", "\\subsection{Opportunities for Further Integration}"),
    "s644": ("60-sns.tex", "A single application could combine"),
    "h645": ("60-sns.tex", "\\subsection{Opportunities for Further Investigation}"),
    "opt": ("60-sns.tex", "Optimized settings were rerun"),
    "resopen": ("60-sns.tex", "On the Gait2392 human model and on the CAD model of the robot"),
    "cadcrit": ("60-sns.tex", "The CAD tests distinguished lifting a foot"),
    "cadtest": ("60-sns.tex", "The placement test compared two pressure-driven"),
    "cadres": ("60-sns.tex", "met the forward placement criterion on eight of twelve touchdowns"),
    "bridge": ("60-sns.tex", "In the CAD test through Simulink"),
    "caddisc": ("60-sns.tex", "The CAD robot illustrates why a test of foot placement"),
    "comboptr": ("60-sns.tex", "reports a later pass on BiW2Lvar+"),
    "comboh": ("95-AppendixD.tex", "\\subsection{Timing Set Without Sensory Input"),
    "tair": ("95-AppendixD.tex", "\\label{tab:app_combined_air}"),
    "fair": ("95-AppendixD.tex", "\\label{fig:app_combined_neural_air}"),
    "tgnd": ("95-AppendixD.tex", "\\label{tab:app_combined_ground}"),
    "fovl": ("95-AppendixD.tex", "\\label{fig:app_combined_overlay}"),
    "fgnd": ("95-AppendixD.tex", "\\label{fig:app_combined_neural_ground}"),
    "pneuh": ("95-AppendixD.tex", "\\subsubsection{Pneumatic Actuation of the CAD Linkage}"),
    "tcnt": ("95-AppendixD.tex", "\\label{tab:cad_bpa_counts}"),
    "freplay": ("95-AppendixD.tex", "\\label{fig:cad_cam_transfer}"),
    "firstp": ("95-AppendixD.tex", "The first test with pressure-driven actuators"),
    "bridgeh": ("95-AppendixD.tex", "\\subsubsection{Closed-Loop Test Through the MuJoCo--Simulink Bridge}"),
    "placeh": ("95-AppendixD.tex", "\\subsubsection{Forward Foot Placement in MuJoCo}"),
    "fcost": ("95-AppendixD.tex", "\\subsection{Force and Joint-Resistance Comparisons}"),
    "ch7cad": ("70-overall.tex", "identified two quantities that must be checked"),
    "ch7a": ("70-overall.tex", "Each part of this dissertation supplies one step"),
    "ch7b": ("70-overall.tex", "A change to the BPA actuator model enters"),
    "ch7c": ("70-overall.tex", "An improved CAD model or a moved actuator attachment"),
    "ch7d": ("70-overall.tex", "A model scaled in OpenSim"),
    "ch7e": ("70-overall.tex", "Moving a neural model to a different mechanical model"),
    "conc": ("80-conclusion.tex", "brought the neural controller, the BPA force model"),
    "abs": ("02-abstract.tex", "144 simulated BPAs"),
}
for k, (name, needle) in A.items():
    K[k] = ln(name, needle)
print(" ".join(f"{k}={v}" for k, v in K.items()))

TXT = f"""# Per-directive check, final pass of 2026-12-11 (build z29)

Files in `Draft_ZCode_20261203\\`. Chapter 6 = `chapters\\60-sns.tex`, Appendix D = `chapters\\95-AppendixD.tex`,
Chapter 7 = `chapters\\70-overall.tex`, Conclusion = `chapters\\80-conclusion.tex`, abstract = `chapters\\02-abstract.tex`.
Line numbers below are `chapter:line` in the files as delivered. Copies before each edit: `Notes\\zcode_pass_20261211\\scripts\\`
(`*.before_y7.tex`, `*.before_cad_port.tex`). Patch scripts that made the edits are in the same folder.

## Verification
- Build `build_z29`: 4 passes, 413 pages, 0 error lines, 0 undefined references, 0 overfull boxes, 0 "??" in the PDF text.
- Two warnings remain, both older than this pass: "Float too large" at Appendix D lines 60 and 165.
- `Notes\\advisor_feedback_history\\review.py` on Chapters 6 and 7, Appendix D, the Conclusion, and the abstract:
  exit 0, 527 advisor signals, 489 passage/caption/table units, 0 saved judgments missing or stale, 0 reopened, 0 Results openings flagged.
- Delivered: `Bolen_Dissertation.pdf` (413 pages) and `Bolen_Dissertation.zip` (29 source files, 205 figure files) at the Dissertation folder root.

## A. Results order (Ben's ruling of 11 Dec, about 04:50, given as the answer to my question)
| Ben's words | Where | What is there |
|---|---|---|
| 6.3.1 BiW2Lvar+ stage 4 results | {K['h631']} | "Stage 4 on the BiW2Lvar+ Human Model", unchanged in this pass |
| 6.3.2 AARL robot (CAD, Y7) stage 4 results | {K['h632']} | "Stage 4 on the CAD Robot": ideal-actuator trial, pressure-driven placement test, bridge test |
| End of 6.3.2 points to the appendix for the curriculum results of all models, in as far as they exist | {K['end632']} | One paragraph listing the Appendix D part for each model in the Table 6.2 list |
| 6.3.3 resetting and non-resetting deletions, led by an easy two-layer model, linked to Deng and Rybak | {K['h633']} heading; {K['lead']} lead; {K['sim']} similarity | Lead: the reduced Deng circuit on one W2L leg; rhythm-generator stimulus shifts later bursts by 0.211 cycles (resetting); pattern-formation stimulus or motor-neuron inhibition leaves them on schedule (non-resetting). Next: the same two responses in the rebuilt two-level model of Rybak, and the W2L 1 Hz and 2 Hz periods against Deng (2022) |
| Then the W2L deletions on the ground and the Gait2392 stimuli | {K['w2l']}; {K['gait']} | Kept as before, reordered after the lead |
| End of 6.3.3 lists the appendix parts for all other resetting and non-resetting tests | {K['end633']} | Rybak checks, reduced Deng stimulus series, W2L deletions and pushes, BiW2Lvar+ stimuli and repeats under noise, Di Russo reset by first loading, pendulum recovery |
| 6.3.4 computational performance | {K['h634']}; higher-fidelity actuator and joint models at {K['perf']} | Speed-ups table, then tendon compliance (3.26 s rigid, 6.66 s compliant) and the joint-stop impedance test |

Ben's first note said the AARL robot results "should be section 6.3.3"; his answer to my question placed them in 6.3.2, which is where they are.

## B. Ben's numbered directives (re-sent 11 Dec)
| Directive | Where | Status |
|---|---|---|
| 6.2.2.6: damping (muscle and joint), retitle "Force, Damping, and Stiffness models" | {K['d1h']}; {K['d1damp']} | Done. Tendon compliance, muscle damping, joint damping and stiffness, and contact damping are named as separate quantities. Direction of each effect only; values not written (flag 4) |
| 6.2.2.6: reference the ideal tension actuator with the main force model | {K['d1a']} | Done |
| 6.2.2.6: adapter blocks, MN to BPA force and MN to pressure, and hysteresis | {K['d1a']}; {K['d1hyst']} | Done: pressure-command adapter, force-command adapter, hysteresis approximation in the CAD model (pointer to Appendix D {K['pneuh']}) |
| 6.2.3.2: topic sentence on scoring, matching, comparing to reference walking | {K['d2topic']} | Done |
| 6.2.3.2: name the reference database of gaits | {K['d2lib']} | Done (43 cycles: 32 running trials from eight subjects, ten predictive walking records, one predicted cycle) |
| 6.2.3.2: spell out which benchmarks are Ben's own | {K['d2own']} | Done |
| 6.2.3.3 "Replication of existing models from literature": Rybak, Di Russo and Deng, exact results within tolerance, AnimatLab models in MuJoCo, SNS-Toolbox demos in SNS-Simscape | {K['d3h']}; {K['d3val']}; {K['d3deng']}; {K['d3exact']}; {K['d3anim']}; {K['d3demo']} | Done; results in 6.3.3 ({K['sim']}). Di Russo wording carried from both drafts, not verified (flag 3) |
| End of 6.3.2 points to Appendix D for curriculum results of all models | {K['end632']} | Done |
| End of 6.3.3 points to Appendix D for other resetting and non-resetting tests | {K['end633']} | Done, as a list |
| 6.3.4: computational performance of higher-fidelity actuator and joint models | {K['perf']} | Done |
| Discussion 6.4.1 "Validation of tools" (6.3.1 and 6.3.2 worked, so the tools worked; SNS-Simscape confidence from the demonstrations in 6.2.2.5) | {K['h641']}; {K['s641a']}; {K['s641b']} | Done |
| 6.4.2 "Transferring Between Models" | {K['h642']} | Done |
| 6.4.3 "Modifying Sensory and Mechanical Support", new topic sentence | {K['h643']}; {K['s643']} | Done |
| 6.4.4 "Opportunities for Further Integration": an application combining all capabilities | {K['h644']}; {K['s644']} | Done |
| 6.4.5 "Opportunities for further investigation", leading into Chapter 7 | {K['h645']} | Done; closes by pointing to Chapter 7 |
| Chapter 7: not only future work; tie the sections together; "what do I do" workflow examples | 7:{K['ch7a'].split(':')[1]} to 7:{K['ch7e'].split(':')[1]} | New in this pass: five paragraphs at the end of Chapter 7 (tie-together sentence; changed BPA model; improved CAD model or moved attachment; scaled OpenSim model or moved origin and insertion; neural model moved to another mechanical model). Written from the Chapter 6 method sections; no new script names or numbers (flag 13) |
| Chapter 7 and Conclusion should talk about the CAD robot (Ben: "Obviously talk about it in chapter 6, appendices, chapter 7, and conclusion") | {K['ch7cad']}; {K['conc']} | Done: one paragraph each. Abstract sentence at {K['abs']} |
| Best of both drafts; topic sentences and flow; flagged words; meaning before numbers; introduce programs first | {K['opt']}; {K['resopen']} | "selected" replaced where "optimized" or "chosen" is meant. Remaining in Chapter 6: the figure file name `robot_routes_selected.pdf` and its label (6:194, 6:197) and "self-selected speeds" (quoted term of the cited study). No "we", "our", "sleeve", "basin", "hold-out", "plant" for the body, or em dash in Chapter 6 |

## C. Taken from Codex's newest draft (Y7); numbers not re-run by me
| Piece | Where |
|---|---|
| CAD implementation paragraphs (MuJoCo; 72 BPAs at 27 sites on each side) | 6:208 to 6:212 |
| CAD tests, placement test (Methods) | {K['cadcrit']}; {K['cadtest']} |
| CAD results: eight of twelve forward placements after tuning, none before; ankle 426 mm behind the hip to 110 mm ahead; 35 mm threshold; 36 ms lead; knee flexion 25.2 to 29.1 degrees; pelvic tilt 19.4 forward to 6.2 backward; guide moment 101.1 to 33.4 N m; 370 mm pelvic displacement | {K['cadres']} to 6:381; figures `cad_bpa_stepping.pdf`, `cad_landings.pdf` |
| Bridge paragraph; Discussion paragraph on foot placement | {K['bridge']}; {K['caddisc']} |
| Appendix D: bridge test and placement test, table of placement measures | D:{K['bridgeh'].split(':')[1]} to D:{K['placeh'].split(':')[1]} and following |
| Appendix D: force and joint-resistance comparisons | {K['fcost']} |
| Appendix D: pneumatic actuation (72 against 69 BPAs per side; 4.0 and 1.5 mm tendon additions; 620 kPa limit; 40 and 60 ms filling and venting; 12 percent hysteresis, 80 ms), BPA count table, knee-torque replay (39.86, 39.54, 61.18, 34.25 N m; 454.3 kPa; RMS errors 2.26, 1.22, 4.22, 4.30 N m) and its figure | {K['pneuh']}; {K['tcnt']}; {K['freplay']} |
| Chapter 7 paragraph: two quantities to check on the assembled robot | {K['ch7cad']} |
| Conclusion paragraph: 144 BPAs, 54 pressure commands, 77.5 percent, six clearances per foot, eight of twelve | {K['conc']} |
| Abstract sentence | {K['abs']} |

One correction of my own earlier port: an Appendix D paragraph still ended "The CAD stepping trial used ideal actuators on all 54 routes", which contradicted the pressure-driven sections after it. It now sits after the ideal-trial force requirement and ends "The stepping trial above used ideal actuators on all 54 routes, and the trials reported next replaced every route with BPAs" ({K['firstp']}).

## D. Results from this session's own simulation runs (in Appendix D)
| Piece | Where |
|---|---|
| Timing set with the sensory input disconnected; sensory strengths found in air; support removed on the ground | {K['comboh']} |
| Air table, neural traces without and with sensory input, ground table, kinematic overlays against human walking, neural traces on the ground | {K['tair']}; {K['fair']}; {K['tgnd']}; {K['fovl']}; {K['fgnd']} |
| Pointer from Chapter 6 | {K['comboptr']} |
| Trial files, figures, configurations, scripts | `Code\\MuJoCo_SNS\\spinal\\reports_20261211\\` |

## E. Flagged for Ben; nothing below was changed silently
1. Every CAD robot (Y7) number in the dissertation is Codex's. I did not re-run those trials. The full list is in Section C.
2. Swing counts: the older Codex draft said the pressure-driven model completed "seven right and six left swings"; Y7 says six qualifying swings per side and eight of twelve forward placements. The chapter keeps both readings: "six qualifying swings per side" ({K['cadres']}) and "seven right and six left swings" for the bridge test, counting the swing in progress when scoring began (6:381). Please confirm that is the intended reading.
3. Di Russo: "The controller of Di Russo walked on its original mechanical model in a local replay" (Appendix D) and the matching sentence in 6.2.3.3 are in both drafts. The repository note `Code\\MuJoCo_SNS\\spinal\\dirusso_gait2392\\DI_RUSSO_PAPER_CODE_COMPARISON.md` says the work is not a claim to have reproduced the published walking results. Confirm or reword.
4. Damping: only the direction of each effect is stated ({K['d1damp']}). The values exist in `Code\\MuJoCo_SNS\\spinal\\physics_fidelity\\EXPERIMENT_RECORD.md` and were not written in.
5. The two timing values 0.318 ms and 0.328 ms ({K['perf']}) are carried from Codex; I did not find the script that produced them.
6. Citation removed: `\\citep{{hamner_muscle_2013}}` had no entry in `thesis.bib` and the Zotero lookup returned nothing. The sentence on the 32 running trials ({K['d2lib']}) now has no citation.
7. Kinematic overlays use the Ong 0.75 m/s walking record from `spinal\\gait_refs\\`. The raw running files with pelvis tilt are not on this machine.
8. Pelvic tilt: you said normal is about 6 degrees. The CAD table (Codex) reads 19.4 forward to 6.2 backward. In my combined-controller trial the pelvis averages 3.2 degrees forward with the torso 3 to 5 degrees forward.
9. Word substitutions made in this pass (your standing rules): "held-out" to "validation" (Appendix D, two places); Chapter 7 "our isometric test jig" to "the isometric test jig", "range we tested" to "tested range", "We used" to "I used", "In our earlier evaluation" to "In an earlier evaluation", "selected settings" to "optimized settings", "selected controller" to "chosen controller"; Appendix D "For our course project" to "For a course project"; abstract "selected human-muscle reference torques" to "chosen human-muscle reference torques". The abstract edit is one word; say if you want it back.
10. Left as is: "self-selected speeds" (term of the cited study); file name `robot_routes_selected.pdf` and its label; "absorb a landing load" in Chapter 7 (biomechanics sense); file name `cad_landings.pdf` and its label, and its artwork still says "Landing" (Codex's figure; renaming was not requested).
11. W2Lvar and s3k have no curriculum sections of their own in Appendix D; the pointer at the end of 6.3.2 lists what exists.
12. Y7 Appendix D material not ported (Codex-only tables and figures: model test index, controller tests, lumbar moments, spike pair, and nine figures). My Appendix D covers those topics under its own sections.
13. The Chapter 7 workflow paragraphs are new procedural text. They name no script and no number. Check that they read as your own practice.
14. Simulation items not done (details in `Code\\MuJoCo_SNS\\spinal\\reports_20261211\\REPORT.md`): FSA calculation not modified and not re-run; step 3 (contact gains) was probed with eight wiring trials instead of a search; sideways weight shift not achieved; support removed to zero lift only with a fore-aft tether of 500 N/m and 20 N s/m still attached.

## F. What to commit
- `Draft_ZCode_20261203\\chapters\\`: `60-sns.tex`, `95-AppendixD.tex`, `70-overall.tex`, `80-conclusion.tex`, `02-abstract.tex`.
- `Figures\\60-sns\\`: `cad_bpa_stepping.pdf` and `.alt.txt`, `cad_landings.pdf` and `.alt.txt` (new); `cad_bpa_comparison.pdf` and `.alt.txt` removed here (moved to `Figures\\95-AppendixD\\`).
- `Figures\\95-AppendixD\\`: `cad_bpa_comparison.*` (moved), `cad_cam_torque_replay.*` (new), `app_combined_overlay.*`, `app_combined_neural_air.*`, `app_combined_neural_ground.*` (new).
- `Notes\\zcode_pass_20261211\\` (this file, the review output, `scripts\\`).
- `Code\\MuJoCo_SNS\\spinal\\reports_20261211\\` (new folder), `Code\\MuJoCo_SNS\\spinal\\audit_signs.py`.
- Root `Bolen_Dissertation.pdf` and `Bolen_Dissertation.zip`.
- `Dissertation\\Archive\\delivery_before_combination_20261211\\` holds the 8 Dec delivery that these replaced.
"""

old = N.joinpath("DIRECTIVE_COMPLIANCE.md").read_text(encoding="utf-8")
head = "# Per-directive check, dissertation pass of 2026-12-11"
assert old.startswith(head)
body = TXT.strip() + "\n\n---\n\n# Earlier pass of the same day (10 Dec annotations; kept as written)\n" + old[len(head):]
N.joinpath("DIRECTIVE_COMPLIANCE.md").write_text(body, encoding="utf-8")
Path(r"D:\temp\queue_20261211\DISS_COMPLIANCE_20261211.md").write_text(TXT.strip() + "\n", encoding="utf-8")
print("written", len(body), "chars")
