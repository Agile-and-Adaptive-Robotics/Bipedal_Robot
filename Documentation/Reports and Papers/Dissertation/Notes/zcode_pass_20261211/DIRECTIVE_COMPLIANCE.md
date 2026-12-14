# Per-directive check, final pass of 2026-12-11 (build z29)

Superseded by `Notes\zcode_pass_20261211b\DIRECTIVE_COMPLIANCE.md` (second pass of the same day, build z36).

Files in `Draft_ZCode_20261203\`. Chapter 6 = `chapters\60-sns.tex`, Appendix D = `chapters\95-AppendixD.tex`,
Chapter 7 = `chapters\70-overall.tex`, Conclusion = `chapters\80-conclusion.tex`, abstract = `chapters\02-abstract.tex`.
Line numbers below are `chapter:line` in the files as delivered. Copies before each edit: `Notes\zcode_pass_20261211\scripts\`
(`*.before_y7.tex`, `*.before_cad_port.tex`). Patch scripts that made the edits are in the same folder.

## Verification
- Build `build_z29`: 4 passes, 413 pages, 0 error lines, 0 undefined references, 0 overfull boxes, 0 "??" in the PDF text.
- Two warnings remain, both older than this pass: "Float too large" at Appendix D lines 60 and 165.
- `Notes\advisor_feedback_history\review.py` on Chapters 6 and 7, Appendix D, the Conclusion, and the abstract:
  exit 0, 527 advisor signals, 489 passage/caption/table units, 0 saved judgments missing or stale, 0 reopened, 0 Results openings flagged.
- Delivered: `Bolen_Dissertation.pdf` (413 pages) and `Bolen_Dissertation.zip` (29 source files, 205 figure files) at the Dissertation folder root.

## A. Results order (Ben's ruling of 11 Dec, about 04:50, given as the answer to my question)
| Ben's words | Where | What is there |
|---|---|---|
| 6.3.1 BiW2Lvar+ stage 4 results | 6:321 | "Stage 4 on the BiW2Lvar+ Human Model", unchanged in this pass |
| 6.3.2 AARL robot (CAD, Y7) stage 4 results | 6:348 | "Stage 4 on the CAD Robot": ideal-actuator trial, pressure-driven placement test, bridge test |
| End of 6.3.2 points to the appendix for the curriculum results of all models, in as far as they exist | 6:405 | One paragraph listing the Appendix D part for each model in the Table 6.2 list |
| 6.3.3 resetting and non-resetting deletions, led by an easy two-layer model, linked to Deng and Rybak | 6:407 heading; 6:409 lead; 6:411 similarity | Lead: the reduced Deng circuit on one W2L leg; rhythm-generator stimulus shifts later bursts by 0.211 cycles (resetting); pattern-formation stimulus or motor-neuron inhibition leaves them on schedule (non-resetting). Next: the same two responses in the rebuilt two-level model of Rybak, and the W2L 1 Hz and 2 Hz periods against Deng (2022) |
| Then the W2L deletions on the ground and the Gait2392 stimuli | 6:413; 6:422 | Kept as before, reordered after the lead |
| End of 6.3.3 lists the appendix parts for all other resetting and non-resetting tests | 6:424 | Rybak checks, reduced Deng stimulus series, W2L deletions and pushes, BiW2Lvar+ stimuli and repeats under noise, Di Russo reset by first loading, pendulum recovery |
| 6.3.4 computational performance | 6:426; higher-fidelity actuator and joint models at 6:444 | Speed-ups table, then tendon compliance (3.26 s rigid, 6.66 s compliant) and the joint-stop impedance test |

Ben's first note said the AARL robot results "should be section 6.3.3"; his answer to my question placed them in 6.3.2, which is where they are.

## B. Ben's numbered directives (re-sent 11 Dec)
| Directive | Where | Status |
|---|---|---|
| 6.2.2.6: damping (muscle and joint), retitle "Force, Damping, and Stiffness models" | 6:248; 6:256 | Done. Tendon compliance, muscle damping, joint damping and stiffness, and contact damping are named as separate quantities. Direction of each effect only; values not written (flag 4) |
| 6.2.2.6: reference the ideal tension actuator with the main force model | 6:258 | Done |
| 6.2.2.6: adapter blocks, MN to BPA force and MN to pressure, and hysteresis | 6:258; 6:258 | Done: pressure-command adapter, force-command adapter, hysteresis approximation in the CAD model (pointer to Appendix D D:507) |
| 6.2.3.2: topic sentence on scoring, matching, comparing to reference walking | 6:289 | Done |
| 6.2.3.2: name the reference database of gaits | 6:303 | Done (43 cycles: 32 running trials from eight subjects, ten predictive walking records, one predicted cycle) |
| 6.2.3.2: spell out which benchmarks are Ben's own | 6:293 | Done |
| 6.2.3.3 "Replication of existing models from literature": Rybak, Di Russo and Deng, exact results within tolerance, AnimatLab models in MuJoCo, SNS-Toolbox demos in SNS-Simscape | 6:307; 6:309; 6:309; 6:313; 6:313; 6:315 | Done; results in 6.3.3 (6:411). Di Russo wording carried from both drafts, not verified (flag 3) |
| End of 6.3.2 points to Appendix D for curriculum results of all models | 6:405 | Done |
| End of 6.3.3 points to Appendix D for other resetting and non-resetting tests | 6:424 | Done, as a list |
| 6.3.4: computational performance of higher-fidelity actuator and joint models | 6:444 | Done |
| Discussion 6.4.1 "Validation of tools" (6.3.1 and 6.3.2 worked, so the tools worked; SNS-Simscape confidence from the demonstrations in 6.2.2.5) | 6:450; 6:452; 6:456 | Done |
| 6.4.2 "Transferring Between Models" | 6:462 | Done |
| 6.4.3 "Modifying Sensory and Mechanical Support", new topic sentence | 6:472; 6:474 | Done |
| 6.4.4 "Opportunities for Further Integration": an application combining all capabilities | 6:478; 6:480 | Done |
| 6.4.5 "Opportunities for further investigation", leading into Chapter 7 | 6:482 | Done; closes by pointing to Chapter 7 |
| Chapter 7: not only future work; tie the sections together; "what do I do" workflow examples | 7:126 to 7:134 | New in this pass: five paragraphs at the end of Chapter 7 (tie-together sentence; changed BPA model; improved CAD model or moved attachment; scaled OpenSim model or moved origin and insertion; neural model moved to another mechanical model). Written from the Chapter 6 method sections; no new script names or numbers (flag 13) |
| Chapter 7 and Conclusion should talk about the CAD robot (Ben: "Obviously talk about it in chapter 6, appendices, chapter 7, and conclusion") | 7:84; 8:14 | Done: one paragraph each. Abstract sentence at A:7 |
| Best of both drafts; topic sentences and flow; flagged words; meaning before numbers; introduce programs first | 6:53; 6:319 | "selected" replaced where "optimized" or "chosen" is meant. Remaining in Chapter 6: the figure file name `robot_routes_selected.pdf` and its label (6:194, 6:197) and "self-selected speeds" (quoted term of the cited study). No "we", "our", "sleeve", "basin", "hold-out", "plant" for the body, or em dash in Chapter 6 |

## C. Taken from Codex's newest draft (Y7); numbers not re-run by me
| Piece | Where |
|---|---|
| CAD implementation paragraphs (MuJoCo; 72 BPAs at 27 sites on each side) | 6:208 to 6:212 |
| CAD tests, placement test (Methods) | 6:295; 6:297 |
| CAD results: eight of twelve forward placements after tuning, none before; ankle 426 mm behind the hip to 110 mm ahead; 35 mm threshold; 36 ms lead; knee flexion 25.2 to 29.1 degrees; pelvic tilt 19.4 forward to 6.2 backward; guide moment 101.1 to 33.4 N m; 370 mm pelvic displacement | 6:359 to 6:381; figures `cad_bpa_stepping.pdf`, `cad_landings.pdf` |
| Bridge paragraph; Discussion paragraph on foot placement | 6:458; 6:470 |
| Appendix D: bridge test and placement test, table of placement measures | D:543 to D:561 and following |
| Appendix D: force and joint-resistance comparisons | D:768 |
| Appendix D: pneumatic actuation (72 against 69 BPAs per side; 4.0 and 1.5 mm tendon additions; 620 kPa limit; 40 and 60 ms filling and venting; 12 percent hysteresis, 80 ms), BPA count table, knee-torque replay (39.86, 39.54, 61.18, 34.25 N m; 454.3 kPa; RMS errors 2.26, 1.22, 4.22, 4.30 N m) and its figure | D:507; D:513; D:540 |
| Chapter 7 paragraph: two quantities to check on the assembled robot | 7:84 |
| Conclusion paragraph: 144 BPAs, 54 pressure commands, 77.5 percent, six clearances per foot, eight of twelve | 8:14 |
| Abstract sentence | A:7 |

One correction of my own earlier port: an Appendix D paragraph still ended "The CAD stepping trial used ideal actuators on all 54 routes", which contradicted the pressure-driven sections after it. It now sits after the ideal-trial force requirement and ends "The stepping trial above used ideal actuators on all 54 routes, and the trials reported next replaced every route with BPAs" (D:505).

## D. Results from this session's own simulation runs (in Appendix D)
| Piece | Where |
|---|---|
| Timing set with the sensory input disconnected; sensory strengths found in air; support removed on the ground | D:364 |
| Air table, neural traces without and with sensory input, ground table, kinematic overlays against human walking, neural traces on the ground | D:375; D:396; D:406; D:431; D:440 |
| Pointer from Chapter 6 | 6:405 |
| Trial files, figures, configurations, scripts | `Code\MuJoCo_SNS\spinal\reports_20261211\` |

## E. Flagged for Ben; nothing below was changed silently
1. Every CAD robot (Y7) number in the dissertation is Codex's. I did not re-run those trials. The full list is in Section C.
2. Swing counts: the older Codex draft said the pressure-driven model completed "seven right and six left swings"; Y7 says six qualifying swings per side and eight of twelve forward placements. The chapter keeps both readings: "six qualifying swings per side" (6:359) and "seven right and six left swings" for the bridge test, counting the swing in progress when scoring began (6:381). Please confirm that is the intended reading.
3. Di Russo: "The controller of Di Russo walked on its original mechanical model in a local replay" (Appendix D) and the matching sentence in 6.2.3.3 are in both drafts. The repository note `Code\MuJoCo_SNS\spinal\dirusso_gait2392\DI_RUSSO_PAPER_CODE_COMPARISON.md` says the work is not a claim to have reproduced the published walking results. Confirm or reword.
4. Damping: only the direction of each effect is stated (6:256). The values exist in `Code\MuJoCo_SNS\spinal\physics_fidelity\EXPERIMENT_RECORD.md` and were not written in.
5. The two timing values 0.318 ms and 0.328 ms (6:444) are carried from Codex; I did not find the script that produced them.
6. Citation removed: `\citep{hamner_muscle_2013}` had no entry in `thesis.bib` and the Zotero lookup returned nothing. The sentence on the 32 running trials (6:303) now has no citation.
7. Kinematic overlays use the Ong 0.75 m/s walking record from `spinal\gait_refs\`. The raw running files with pelvis tilt are not on this machine.
8. Pelvic tilt: you said normal is about 6 degrees. The CAD table (Codex) reads 19.4 forward to 6.2 backward. In my combined-controller trial the pelvis averages 3.2 degrees forward with the torso 3 to 5 degrees forward.
9. Word substitutions made in this pass (your standing rules): "held-out" to "validation" (Appendix D, two places); Chapter 7 "our isometric test jig" to "the isometric test jig", "range we tested" to "tested range", "We used" to "I used", "In our earlier evaluation" to "In an earlier evaluation", "selected settings" to "optimized settings", "selected controller" to "chosen controller"; Appendix D "For our course project" to "For a course project"; abstract "selected human-muscle reference torques" to "chosen human-muscle reference torques". The abstract edit is one word; say if you want it back.
10. Left as is: "self-selected speeds" (term of the cited study); file name `robot_routes_selected.pdf` and its label; "absorb a landing load" in Chapter 7 (biomechanics sense); file name `cad_landings.pdf` and its label, and its artwork still says "Landing" (Codex's figure; renaming was not requested).
11. W2Lvar and s3k have no curriculum sections of their own in Appendix D; the pointer at the end of 6.3.2 lists what exists.
12. Y7 Appendix D material not ported (Codex-only tables and figures: model test index, controller tests, lumbar moments, spike pair, and nine figures). My Appendix D covers those topics under its own sections.
13. The Chapter 7 workflow paragraphs are new procedural text. They name no script and no number. Check that they read as your own practice.
14. Simulation items not done (details in `Code\MuJoCo_SNS\spinal\reports_20261211\REPORT.md`): FSA calculation not modified and not re-run; step 3 (contact gains) was probed with eight wiring trials instead of a search; sideways weight shift not achieved; support removed to zero lift only with a fore-aft tether of 500 N/m and 20 N s/m still attached.

## F. What to commit
- `Draft_ZCode_20261203\chapters\`: `60-sns.tex`, `95-AppendixD.tex`, `70-overall.tex`, `80-conclusion.tex`, `02-abstract.tex`.
- `Figures\60-sns\`: `cad_bpa_stepping.pdf` and `.alt.txt`, `cad_landings.pdf` and `.alt.txt` (new); `cad_bpa_comparison.pdf` and `.alt.txt` removed here (moved to `Figures\95-AppendixD\`).
- `Figures\95-AppendixD\`: `cad_bpa_comparison.*` (moved), `cad_cam_torque_replay.*` (new), `app_combined_overlay.*`, `app_combined_neural_air.*`, `app_combined_neural_ground.*` (new).
- `Notes\zcode_pass_20261211\` (this file, the review output, `scripts\`).
- `Code\MuJoCo_SNS\spinal\reports_20261211\` (new folder), `Code\MuJoCo_SNS\spinal\audit_signs.py`.
- Root `Bolen_Dissertation.pdf` and `Bolen_Dissertation.zip`.
- `Dissertation\Archive\delivery_before_combination_20261211\` holds the 8 Dec delivery that these replaced.

---

# Earlier pass of the same day (10 Dec annotations; kept as written)


Scope: Ben's dissertation annotations on the 10 Dec report ("Appendix D clunky and Di Russo to the appendix"; "I gave
you instructions to do this" on the Appendix D read-through and the per-directive check). Build set:
`Draft_ZCode_20261203\chapters\`. Two files changed: `60-sns.tex` and `95-AppendixD.tex`. No other file touched.

## 1. "Appendix D smoother" - DONE (read-through of all 120 prose paragraphs)
| Line | What was wrong | What changed |
| --- | --- | --- |
| 107 | One sentence of about sixty words held both the two runs and the five compared quantities | Split in two: the two runs, then what both gave |
| 109 | The observation came before the rule that explains it; "therefore" twice in three sentences | Rule first, then the observation; one "therefore", one "thus" |
| 117 | "It contained one complete stride per leg" had no clear antecedent | Named once: "over the one complete stride per leg that the recording contains" |
| 191 | Criteria sat between the topic sentence and the result | Result follows the topic sentence; "The criteria were as follows." introduces the criteria |
| 122, 130, 136, 424 | Six uses of "mounting" (Ben: "I don't know what you mean by mounting") | "assumed a fixed starting contraction", "assumptions about how each BPA would be installed", "Installing each survey design", "choose where each BPA is installed", "a change in how far contracted it starts", "the installed span" |
Scan: no "sleeve", "plant" (as a noun for the body), "basin", "hold-out", "Hunt-lineage", "Hunt model", "silent route", or em-dash in the Appendix D prose.

## 2. "Di Russo to the appendix" - DONE on 10 Dec, verified today
`60-sns.tex` contains no "Di Russo" (0 matches). The subsection is `95-AppendixD.tex:426`, label `sec:app_dirusso_attempt`.

## 3. "Sections 1 and 3a results written into the chapter" - DONE
New paragraph `60-sns.tex:299`, in "Contact Feedback and Locomotion", before the robot-counterpart paragraph. It gives:
the fitted controller stepping in place (right five, left four, about 38 % of body weight); sensory pathways onto the rhythm
cells at 5 to 10 % of the W2Lvar network's (888 cells) conductance, all four settings accepted with 36.8 to 37.6 %; 4 % to
the interneurons only accepted; 15, 20, 30, 50, 100 % not accepted; hip-rotation, hip-abduction, foot and toe layers
(1.2 % and 36.2 %; all four 1.7 % and 36.7 %; hip abduction alone 10.2 % and 45.2 %).
Sources: `D:\temp\queue_20261210\CHECKPOINT.md` sections 1 and 3a; trial files in `D:\temp\queue_20261210\repeats\`,
`connected_true\`, `layers\`; the 38 % is the record `connected_true\cs_all_010` (2.9 % spring + 35 % lift).

## 4. "Clean build and per-directive check" - DONE
`Draft_ZCode_20261203\build_16\main.pdf`: 4 passes, 0 error lines, 0 undefined references, 0 overfull boxes. Pages: build 14 365, build 15 366, build 16 366.
Script: `D:\temp\queue_20261211\tools\diss_patch_1211.py` and `diss_patch_1211b.py` (each replacement checked to match once).

## Flagged for Ben, nothing changed
1. "held-out" at `60-sns.tex:251`, `95-AppendixD.tex:366` and `368`. Your term rule says validation.
2. Air period with sensory return: `60-sns.tex:263` says 1.305 s; `95-AppendixD.tex:254` says the updated four-stage fit
   passed with 1.292 s. Two different items, or one number to reconcile?
3. Fifteen short notes of one or two sentences remain in Appendix D (lines 34, 50, 80, 93, 140, 168, 179, 256, 372, 385,
   397, 523, 532, 540, 587). They are table notes, lead-ins to a listing, or figure notes; your call.
4. The numbers of the new paragraph live in session files outside the repository. To keep them traceable, a summary table
   or the trial result files need committing, or the paragraph waits.
5. Chapter 6 is normally assembled from `ch6_outline\parts\` by `assemble_ch6.py`. I edited `chapters\60-sns.tex`
   directly, so the parts are behind by this one paragraph.
6. "limit" stays where it names a joint-range criterion (for example `95-AppendixD.tex:405`, "above the 1 deg limit").
7. "Stepped in place" in the new paragraph matches the Discussion (`60-sns.tex:354`). The controller is BiW2Lvar+ on the
   Gait2392 human model, the 1,033-cell network of Chapter 6 and Appendix D.
8. The combined-model campaign of today will change these results; the paragraph states the 10 Dec state.
