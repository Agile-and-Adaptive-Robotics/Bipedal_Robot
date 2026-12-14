# Per-directive check, second pass of 2026-12-11 (build z37)

Working copy: `Draft_ZCode_20261203\`. Chapter 6 = `chapters\60-sns.tex`, Appendix D = `chapters\95-AppendixD.tex`,
Chapter 7 = `chapters\70-overall.tex`, Conclusion = `chapters\80-conclusion.tex`. Line numbers are `file:line` as delivered.
Before-copies of every edited file: `Dissertation\Archive\zcode_pass_20261211b_before\` (gitignored).
Patch scripts, in the order they ran: `Notes\zcode_pass_20261211b\scripts\`. Builds are outside the repo:
`D:\temp\zcode_pass_20261211b\build_z37` (build of record).

## Verification
- Build z37: 4 passes, 0 error lines, 0 undefined references, 0 overfull lines, 0 oversized floats, 430 pages (z29: 413).
- Pages by chapter against z29: Chapters 1 to 6 start on the same pages; Chapter 7 starts one page later; the other 16 pages are in Appendix D (Codex's five ported subsections with nine figures).
- Pages looked at: Table 6.1 (p. 138), Table 6.2 (p. 152), Table 6.3 (p. 170), heading 6.2.1.1 (p. 137), Table of Contents (p. iv).
- `review.py` on Chapters 6, 7, 8, and Appendix D with `--check-results-openings`: 527 signals, 0 saved judgments missing or stale, 0 reopened, 0 Results openings flagged.
- Delivery: `Bolen_Dissertation.pdf` (29.0 MB) is byte-identical to build z37; `Bolen_Dissertation.zip` 55.9 MB, 29 source files, 223 figure files, PDF inside is z37.
- No simulation run. No commit, push, Overleaf, or hardware port.

## Directives and where each one landed

| Directive | Result | Evidence |
|---|---|---|
| Remove ZCode's and Codex's changes to the abstract | Restored to the committed text, byte for byte apart from line endings | `02-abstract.tex` equals `git show HEAD` |
| Table 6.1: "Checked" is flagged; columns "Tools (Program) & Functionality & Test"; conductance and controller fitting before SNS-Simscape; links kept; last column says what was done to verify what | Done. Order: model preparation, conductance, controller fitting, SNS-Simscape, interface, sparse update, compliant tendon. Every third-column entry is "X was done, verifying Y" with its link | `60-sns.tex:36-63`, header `:45`, rows `:47-59` |
| Tables never break across pages; rotate sideways instead | Table 6.1 is a one-page landscape table (single spaced, 10 pt) | `60-sns.tex:36` |
| Table 6.2: landscape; "mechanical model family", "SNS name", muscle description in six words or less with footnote citation, one description column; fewer words | Done, six families, five footnotes | `60-sns.tex:141-177`, header `:149`, footnotes from `:170` |
| Table 6.2 content (Li--Deng two-layer CPG after Deng 2019 with knee and ankle synergy; s3k four patterns by gait phase; syn6 six patterns from synergies) | Written that way | `60-sns.tex` rows Li--Deng, s3k, syn6 |
| Knee and arm are one family, "Reflex demonstrations"; pendulum family included | Done | `60-sns.tex:163`, `:166` |
| Chapter 6 opening: revert, keep human benchmark and AARL goal | Committed paragraph restored; one name changed to the AARL biped | `60-sns.tex:4` |
| 6.3.1: use Codex's BiW2Lvar+ results | First paragraph points to the lumbar section; last paragraph is Codex's pelvic-lift result (13.8 N m, 38.2 percent, five right and four left swings) | `60-sns.tex:338`, `:359` |
| Section 6.2.3: FSA, phase response, and stability first; stage 1 deafferented air (Hunt A to C); stage 2 type Ia and II with Ib at zero (part of Hunt D); stage 3 postural reflex network; stage 4 ground with Ib, test and tune, weaning included; stage 5 no harness | Done; Table 6.3 rewritten to match | `60-sns.tex:273-299` |
| Move the stance-fit results out of Methods | Replaced by one methods sentence with a pointer | `60-sns.tex:320` |
| Table D.2: what static optimization is, Python too, why active force, the fourth-order term | Explained | `95-AppendixD.tex:48`, `:78` |
| "Compliant-tendon alternative" becomes a numbered subsubsection with the context first | D.1.2.1, first sentence is yours | `95-AppendixD.tex:82` |
| D.1.3 incoherent; SNS-Toolbox models replicated in SNS-Simscape upfront; reorder | Now D.1.4 with five numbered subsubsections: neuron and synapse blocks, sensory and actuator blocks, graphical editor, interface, interface tests | `95-AppendixD.tex:109-155` |
| Harness mentioned several times before D.4; reorder | New D.1.6 "Virtual Harness and Support" comes before the first use (D.3 intro, `:270`); D.4 retitled to what it holds | `95-AppendixD.tex:157-161`, `:661` |
| Duplicated sections and results | Merged: the pneumatic force test (was in two places) at `:89`; the syn6 standing trial (was in two places) at `:95`; the harness force numbers (were in two places) at `:671` |
| Numbered subsubsections (6.2.1.1) | `secnumdepth` 3 in the preamble; the two lines that stopped numbering in Appendix D removed | `main.tex:157`; 6.2.1.1, 6.2.3.1, D.1.2.1, D.1.4.5 print |
| Table of Contents, List of Tables, List of Figures single spaced | Done | `main.tex:192` |
| Names: robot2327 (2019, 27 actuators per side) and robot2372 (Chapter 4, 72 per side); AARL biped for the CAD-derived model | Chapter 6: 16 and 27 mentions; Chapter 7: 1 and 3; Appendix D: 4 and 17; Conclusion 1; Background 3; Chapter 4: 2; Appendix C: 4. No "CAD robot", "CAD model", "robot counterpart", or "Gait2392 robot" left | first definitions `60-sns.tex:195-197`, `:214` |
| Fix broken references | None were undefined. 88 phrases called a section inside an appendix "Appendix D.x"; now "Section D.x" | 72 in Chapter 6, 7 in Chapter 7, 4 in Chapter 4, 1 each in Chapters 2, A, B, D |
| Cup "at the elbow", comma splice | Fixed | `60-sns.tex:244` |
| Table D.7: "deafferented" and "afferented" | Done | `95-AppendixD.tex:588` |
| "I disabled quadratus femoris, gemelli, and piriformis bilaterally" still true? | Yes for the human model, at load time. Sentence now says when and how | `95-AppendixD.tex:16` |
| No route fails to produce force over the range of motion; remove that statement | Removed in two places: "44 of 54 routes developed force" and the gastrocnemius sentence | gone from `60-sns.tex:396` and `95-AppendixD.tex:178` |
| No "trapezoidal" in a table caption | Removed from the Appendix C caption and from the Chapter 4 sentence; the definition stays in the Appendix C text | `94-AppendixC.tex:497`, `30-torque.tex:777`, definition `94-AppendixC.tex:493` |

## Flagged: removals and rewordings you should know about
1. Results 6.3.1 no longer contains ZCode's 10 December paragraph on added sensory pathways and pattern-formation layers (36.8 to 37.6 percent, hip rotation, hip abduction, 45.2 percent). Those numbers are now nowhere else in the dissertation except 36.8 percent, which belongs to a different trial in Codex's section (`95-AppendixD.tex:387`). Preserved in the before-copy and in `Code\MuJoCo_SNS\spinal\reports_20261211\REPORT.md`.
2. The stance-fit numbers (77.5 and 75.4 percent stance) left Methods (`60-sns.tex` old line 305); the pointer to the overlay section remains.
3. Table 6.1 lost six program glosses to fit one page (OpenSim, SOLIDWORKS, Simscape Multibody, MATLAB, Simulink descriptions). All are glossed in the text at `60-sns.tex:68` and `:83`.
4. Table 6.2 lost its "Test" and "Tools and methods" columns, as you directed; the sentence before the table now says "a short description".
5. Resolved by your annotation: Table 6.2 now says "Linear Hill-type muscles in AnimatLab" for the Li--Deng walker, and its footnote cites Shadmehr and Arbib (1992) and Deng et al. (2023). The sentence is in your Deng draft (`C:\Users\Ben Bolen\Downloads\LM2023_KD.revision.V4.docm`). The draft's second reference, Shadmehr and Wise, "A Mathematical Muscle Model", has no venue or year there, so it is not cited.
6. Stage 5 changed meaning: old stage 5 ("less upward lift") is now part of stage 4; stage 5 is "no harness". One sentence added: the trials in this chapter reach stage 4 and none has completed stage 5.
7. One sentence in 6.2.3 describes a stability calculation (eigenvalues at the operating point, pole of the update). No dissertation section reports its results; only `FSA_WORKED_EXAMPLE` in the draft folder does.
8. Two bibliography entries appended in binary: `fitzpatrick_prc_2020` (`thesis.bib:2509`), cited once at `60-sns.tex:275`, and `shadmehr_mathematical_1992` (after it), cited in the Table 6.2 footnotes (`60-sns.tex:170`).
9. "ToF" was read as Table of Contents, so all three lists were set single spaced.
10. Duplicates merged (see table). The 115.6 to 113.7 N horizontal-force numbers moved from the D.4 intro into D.4.1.
11. The baseline actuator design of the survey (51 BPAs per side) is neither robot2327 nor robot2372 by count, so D.1.7 calls it "the survey baseline" (`95-AppendixD.tex:163`).
12. Appendix A line 9 now says "the rerouted robot model (`gait2392_robotbody`)" because the statement is about the file shared by both versions.
13. Background (`15-background.tex:114,134,149`) and Appendix C (`:440,442,446`) name robot2327. Checked against the files after your comment: `ConnorBipedal.osim` has the Gait2392 bodies, hinge joints, and segment masses, with no four-bar knee and no CAD links, so it is not the robot CAD model.

## Flagged: found, not changed
1. Three passages give the human model's actuator total as 92: `60-sns.tex` (compliant-tendon replay, bridge test) and `95-AppendixD.tex:97` region. Six are disabled at load, so the runner trials drive 86. Not changed because the muscle file each of those tests loaded was not confirmed.
2. Pendulum transfer to Gait2392: dissertation says the harness carried 88 to 90 percent of body weight; `PosturalPilot_20261104\EXPERIMENT_RECORD.md` says 72.46 to 73.80 percent.
3. OpenSim's total fiber force from the static-optimization run is not usable (soleus 0 N for the stride, biceps femoris short head about 62,000 N mean). Not written into the dissertation because no saved script or output was found for those two numbers. Table D.2 uses active force.
4. "Selected (%)" remains as a column header in Chapter 4 and Appendix C tables (`94-AppendixC.tex:501`), and "selected" remains in Chapters 1, 2, 3, 4, 5, and E where I did not edit.
5. Two tables still run across pages: the script map in Appendix D (`95-AppendixD.tex:929`) and the glossary lists. Both were like that before this pass. Say the word and I will set them on single pages or rotate them.
6. `94-AppendixC.tex:493` still explains the trapezoidal weights as the method (not a caption).
7. Chapter 6 `:318` "self-selected speeds" is the name of a condition in the cited data.
8. Open items a to i from your first message were not touched.

## Annotations Ben made on the delivered PDF of build z37 (file saved 11 December 17:03, Chapter 6)
Six annotations by "Ben Bolen", read with `scripts\pdf_annots.py`. Edits are in the source and build z38 (clean: 0 errors, 0 undefined, 430 pages, `D:\temp\zcode_pass_20261211b\build_z38`). Build z38 was NOT delivered: the root PDF is still the annotated copy until Ben says he is finished marking it.

| Annotation (PDF page) | Passage it sits on | Edit | Evidence |
|---|---|---|---|
| Highlight "route" + note (158): two meanings; say "The OpenSim conversion process" | "The OpenSim route began with the Gait2392 model" | Word changed; the Figure 6.3 caption's "upper/lower route" became "sequence", so "route" means only actuator pathways | `60-sns.tex:71`, `:89` |
| Margin box (158): unclear what MyoConverter did wrong, what is the correction tool, what is MyoConverter; reference frame sooner | The conversion paragraph | Split into two paragraphs: what MyoConverter does; the three defects in its output; the corrections, stated as the author's and separate from the converter; the one change made to the converter for the robot models. Reference-frame sentences moved to the start of the subsection | `60-sns.tex:69`, `:71`, `:73`, `:84` |
| Margin box (160): this is results and discussion, save it for later | "With MuJoCo's native equations, the active force differed by 9 to 58 percent..." | Paragraph moved out of Methods into Discussion 6.4.1 "Validation of Tools"; all numbers kept | `60-sns.tex:469` |
| Highlight + note (162): are you skipping something? IK gives joint frequency, stride length, torques, assumed muscle forces; with these set up RG and PF patterns and MN output | First sentence of "Calculating Synaptic Conductances" | Five sentences added at the start of the subsection stating that chain, then the existing text | `60-sns.tex:97` |

Flagged for these: (a) the three defects are now attributed to MyoConverter's output, which the earlier sentence implied ("the conversion reversed two hip actions"); confirm that is the attribution you want. (b) The corrections are described as "mine and separate from the converter", without naming a script, because the text did not say whether a script or a hand edit made them.

## What to commit
`chapters\02-abstract.tex` (now equals HEAD), `15-background.tex`, `30-torque.tex`, `60-sns.tex`, `70-overall.tex`, `80-conclusion.tex`, `92-AppendixA.tex`, `93-AppendixB.tex`, `94-AppendixC.tex`, `95-AppendixD.tex`, `main.tex`, `thesis.bib`; `Figures\95-AppendixD\` nine new figures with alt text; `Bolen_Dissertation.pdf` and `.zip`; `Notes\zcode_pass_20261211b\`. Old build folders `build_16` and `build_z29` were deleted from the draft folder.
