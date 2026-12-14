# ChatGPT handoff: ZCode work of 11 to 13 December 2026 (dissertation pass and Li walker model)

Written 2026-12-13, late evening, on Ben's instruction. Machine: easteregg2. Repo `D:\GitHub\Bipedal_Robot`, branch
`KneeTestSetup_BenBo_stw`, last commit 1e8e05ba of 2026-12-08. Nothing is committed; Ben commits with GitHub Desktop.
Paths below are relative to the repo root unless they start with `D:\` or `C:\`.

This file replaced the defense-deck handoff of 2026-10-18 on Ben's instruction of 2026-12-13; that text remains in
this file's git history. A dated copy of this document is
`Documentation\Reports and Papers\Dissertation\Notes\zcode_pass_20261212\CHATGPT_HANDOFF_20261213.md`.

## 1. Status in one paragraph

On 13 December Ben asked for the FSA redo and curriculum stages 1 to 5 on Li's walker. Neither has been run. What
exists: a corrected MuJoCo model of Li's walker, the standing-torque analysis recomputed on it and written into
Appendix F (section F.1.6), two time-stepped standing checks, and the records linked in sections 2 and 3. Two of
Ben's corrections from tonight are recorded here but not acted on: where files belong (section 9) and the feedback to
the RG and PF layers (section 8).

## 2. Where the work is: files that show in the change list

| What | Where | State |
|---|---|---|
| Dissertation text, all edits since 8 December | `Documentation/Reports and Papers/Dissertation/Draft_ZCode_20261203/` | The working copy. Chapters 09 to 96 modified, `chapters/97-AppendixF.tex` new (the whole Appendix F), `main.tex`, `thesis.bib`, the FSA tables and worked example. |
| `Documentation/Reports and Papers/Dissertation/Final/` | Same parent folder | Not edited in this pass. It has no Appendix F and none of the edits above. |
| Figures | `Documentation/Reports and Papers/Dissertation/Figures/` | New active figures in `60-sns`, `93-AppendixB`, `95-AppendixD`, `96-AppendixE`, `97-AppendixF`. Superseded figures were moved into each chapter's `Deprecated` folder, which git ignores, so they show as deletions (104). |
| Records of this pass | `Documentation/Reports and Papers/Dissertation/Notes/zcode_pass_20261212/` | `CHECKPOINT.md` (numbered open items 1 to 31), `FINDINGS.md`, `DIRECTIVE_CHECK_20261212.md`, `REFLEX_DEMO_REPAIR_20261212.md`, `CODEX_FIGURE_REQUESTS_20261212.md`, `SOURCES_neuron_appendix.md`, `review_z58.txt`, `review_z59.txt`. |
| Static analysis code and small tables | `.../Notes/zcode_pass_20261212/li_walker/` | `README.md`, `RESULTS.md`, `li_statics.py`, `li_statics_w2l_li.py` (the run of record, eighteen substitutions), `li_step_limit.py`, `li_record_timing.py`, `tables/`. |
| Figure generators and one-off patch scripts | `.../Notes/zcode_pass_20261212/scripts/`, `figure_sources/` | The patch scripts were each applied once and are kept as the record of how the text was changed. |
| Model and time-stepped tools | `Code/MuJoCo_SNS/spinal/w2l_li/` | See section 7. |
| Root handoff | `CHATGPT_HANDOFF.md` | This document. |

Build of record: z59, 470 pages, 0 errors, 0 undefined references, 0 overfull boxes. It is in scratch (section 3) and
was not copied over the root PDF.

## 3. Where the work is: files that do NOT show in the change list

These do not appear in GitHub Desktop. All paths are on easteregg2.

### 3a. Inside the repo but ignored by git

Under `Documentation\Reports and Papers\Dissertation\`:

| Path | What it holds |
|---|---|
| `Archive\zcode_pass_20261212_before\` | The working copy's 21 files (chapters 01 to 96, `main.tex`, `thesis.bib`) as they were at 02:30 on 12 December, before this pass edited them. Diff against these to see every text change of the pass. |
| `Archive\zcode_pass_20261211b_before\` | The same kind of copy for the pass of 11 December (15 files). |
| `Archive\delivery_before_20261211_1419\`, `..._1424\`, `..._1427\`, `..._1439\` | The root PDF and zip as they were before each agent delivery on 11 December. The oldest kept PDF (28.0 MB, dated 2026-12-11 05:35) is in `_1419` and `_1424`; the oldest kept zip (55.9 MB, dated 14:20) is in `_1424`. |
| `Figures\<chapter>\Deprecated\` | Superseded figures. Files tonight: 10-introduction 12, 15-background 44, 20-muscles 3, 30-torque 81, 50-database 16, 60-sns 240, 70-overall 62, 92-AppendixA 2, 93-AppendixB 16, 94-AppendixC 1, 95-AppendixD 12, 96-AppendixE 5, 97-AppendixF 47, components 3. The change list shows 104 figure deletions (17 in 93-AppendixB, 29 in 94-AppendixC, 58 in 95-AppendixD); I did not trace tonight where each one went. |

- `Draft_ZCode_20261203\` also contains a `Figures\` folder and a `preview\` folder; I did not check whether git
  ignores them.
- Not used by this pass: `ProofFinal\build_*`, `LocalBuild`, `tmp`, `zip_extract`, `overleaf_push_*` (no file changed
  there since 11 December).

### 3b. Scratch on D:\temp (outside the repo)

`D:\temp\zcode_pass_20261212\` (331 MB), the whole dissertation pass:

| Item | What it is |
|---|---|
| `build_z59\` | The build of record (`main.pdf`, 470 pages). `build_z58\` and `build_z56\` are the two before it; `build_z59_log.txt`. |
| `before_z41`, `before_z45`, `before_z46`, `before_z49`, `before_z57`, `before_z58`, `before_z59` | The files about to be changed, copied before each build's edit (for a before-and-after diff). |
| `tools\` | The scripts of the pass: the section generators (`patch_li_section_w2l_li.py`, `patch_li_statics_section_w2l_li.py`, `assemble_D.py`, `bib_append2.py`, `build_diss.sh`), the checks (`verify_li_section_w2l_li.py`, `directive_check.py`, `duplabels.py`, `overflow_pages.py`, `eol_check.py`, `eol_check2.py`, `check_frame.py`), the figure scripts (`fig_cad_traces.py`, `fig_curriculum_stages.py`, `fig_layer_deletions.py`, `fig_model_overlay.py`, `fig_w2l_interventions.py`, `figstyle.py`, `figsize_pdf.py`), and analysis and debug helpers (`stand_trace.py`, `stand_window.py`, `t3_breakdown.py`, `t5_ends.py`, `t5_ends2.py`, `aproj_collision.py`, `aproj_limits.py`, `aproj_limits2.py`, `binding_onesided.py`, `fix_li_statics_cells.py`, `arm_compare.py`, `damping_census.py`, `docm_quote.py`, `dirusso_edges.py`, `dirusso_rules.py`, `deng_joints.py`, `deng_layout.py`, `find_*.py`, `dbg_*.py`, and others). |
| `li_statics_w2l_li_r2\` | The static run of record on Li's body: `results.json`, `RESULTS.md`, `tables\` (T1 to T12), `extra_facts.json` and `.txt`, `step_limit.json` and `.txt`, `binding_flags.txt`, `binding_onesided.txt`, `section_verification.txt`, `run_log.txt`. Large grids are here and not in the repo. |
| `li_statics\`, `li_statics_r2\`, `li_statics_w2l_li\`, `li_statics_w2l_li_prev\`, `li_statics_w2l_li_prev2\` | Earlier static runs: the first two on the port's body (12 December), the others first attempts on Li's body. All superseded by `li_statics_w2l_li_r2`. |
| `w2l_li_verify_scratch\` | Model check outputs: `verify_model.txt` and `.json` (current), `verify_model_gear_plus1.*` (from before the sign fix, kept as the record of the wrong expectation). |
| `render_z59\`, `figwork\`, `sheet_*.png`, `tab_arms.png`, `tab_timing.png`, `head_para.png`, `head_subsub.png` | Page renders and figure work. |
| `review_z58_run.txt`, `review_z59.txt`, `review_z59_run.txt`, `tables_z59.txt`, `verify_li_section.txt`, `dry_li_section.txt`, `r2_breakdown.txt` | Outputs of the checks (`review.py`, tables, the section check). |
| `95-AppendixD_before_split.tex` | Appendix D before it was split. |
| `untrusted_codex_src\` | Codex's source as received (not executed). |
| `ml\`, `dbg_grid_out\`, `dbg_main_out\`, `0.05\`, `0.15\`, `0.20\` | Other one-off folders and debug outputs. |

`D:\temp\w2l_li_muscles_20261213\` (3 MB), the model campaign of 13 December:

| Item | What it is |
|---|---|
| `GOAL.md` | The preregistrations as written and the log of everything run, including what is void and why. |
| `stand_v3_rerun\`, `stand_v3b_rerun\` | The two standing runs of record (`stand_*.npz`, `stand_summary.json`, `stand_report.txt`). |
| `stand_v3_invalid_rail_bug\`, `stand_v3_invalid_euler_toe\`, `stand_v3_invalid_rail_velocity_axes\`, `stand_v3_invalid_muscle_sign_H1\`, `stand_v3b_invalid_muscle_sign\` | Void runs, kept with the reason in the name. |
| `verify_r2\`, `verify_r3\` | Model check outputs from before the sign fix. |
| `toe_limit_test.txt` and `.json`, `limits\`, `limits_run.txt` | Limit tests (current). `toe_limit_test_gear_plus1.*` is the void one. |
| `model_before_limit_fix\`, `model_before_gear_fix\` | The model file as it was before each fix. |
| `smoke\` | The stage runner's first smoke test (void). |
| `convert_variants.py`, `frames.py`, `box_world.py`, `raw_bodies.py`, `raw_bodies2.py`, `lengths_check.py`, `joint_raw.py`, `sign_check.py`, `dl_box\` | Evidence scripts for the first finding (section 6); `dl_box\` holds copies of AnimatLab's source, read only. |

Scratch of earlier sessions in the same week, not part of this handoff and not opened tonight:
`D:\temp\zcode_pass_20261211b` (the pass of 11 December: `build_z38`, `tools`, Zotero lookups; its deliveries wrote
the root PDF and zip), `z29_table_fixes`, `dec11_z29_technical`, `dec11_y7_dissertation`,
`ch6_reader_20261211`, `queue_20261211`, `diss_dec11_bpa`, `cad_dec11_phase_audit`, `cad_dec11_placement`,
`W2L_FSA_transfer_20261212`, `FSA_trajectory_20261212`, `robot_connectomes_20261212`,
`kompare20_table_20261212`.

Agent notes, outside the repo: `C:\Users\Ben Bolen\.zcode\cli\memories\projects\bipedal_robot-af70b948e480be95\memory\`
(index `MEMORY.md`). The notes of this pass are `w2l-li-model-standing-tests-20261213`, `mujoco-tendon-motor-sign`,
`li-walker-statics-port-assignment`, `dissertation-file-placement-rule`, `ben-deadline-do-the-directive`.

## 4. What the earlier part of the pass did (11 and 12 December)

Recorded in `CHECKPOINT.md` items 1 to 28 and the files in section 2. I did not re-verify these tonight; they are
listed so the next reader knows what the notes cover.

- Ben's PDF annotations worked through; Appendix D rebuilt to his rules R1 to R13; the reflex demonstrations repaired
  (knee and arm, 14 cells with Di Russo interneurons).
- Chapter 6 Results put in the order Ben set, with Codex's Y7 item; tables never split across pages.
- The standing-torque analysis of Li's walker written on 12 December and placed in Appendix F (section F.1.6), then
  recomputed on the corrected body on 13 December (section 7).
- An FSA worked example (28 pages) and FSA tables in the working copy.

## 5. What was done tonight (13 December, 17:20 to 22:00)

1. Built the corrected model `Code\MuJoCo_SNS\spinal\w2l_li\w2l_li.xml` and `w2l_li_muscles.json` with
   `make_w2l_li_model.py`, from `Neuromechanical_Models\Li Model\walk tester rearranged.aproj` (read only). Only the
   root pose is converted; every local coordinate is kept; a joint reading is Li's angle.
2. Reran the static analysis on that model (`li_statics_w2l_li_r2`, about 18 minutes) and regenerated section F.1.6
   from it with a typed generator; an independent check passes 101 of 101; built z59; ran the table, duplicate-label,
   overflow, and `review.py` checks (527 signals, 538 units, 0 reopened).
3. Model changes after the first time-stepped tests: joint limit time constant 2 ms (Li's limits are rigid); Li's
   toe spring damping 20000 N s/m with the `implicitfast` integrator (the default Euler diverged).
4. Found and fixed a sign error of my own: the muscle motors pushed instead of pulled (section 6, fourth finding).
5. Reran the two preregistered standing checks on the fixed model (section 7).

## 6. The four findings, in order

"Port" means the MuJoCo conversion of the AnimatLab walker that already existed in the repo
(`Code\MuJoCo_SNS\spinal\w2l_mujoco\`, files `w2l_ground.xml`, `w2l_air.xml`, `w2l_mjcf_fixed.xml`, made by
`make_w2l_mjcf.py`). The corrected conversion is `spinal\w2l_li\w2l_li.xml`.

1. The port is not Li's body (18:05). Each child body's rotation was composed as if relative to the world, so foot,
   toe, and both contact pads are turned about the fore-aft axis; box sizes were written in the wrong order, so the
   thigh and shin are 42 cm bars along the hinge axis; its root pose is not Li's. Every W2L MuJoCo result in the
   dissertation before 13 December was produced on it.
2. Joint senses (19:10). AnimatLab reports a hinge angle with the opposite sense to MuJoCo's for the same axis. The
   port corrected that for the knee only, so its hip and ankle limits mean the opposite of Li's.
3. Heel of the sole (19:41). The 12 December analysis measured the back of the sole at the foot box, which hangs
   5.4 mm above the heel pad. The back of the sole is the back edge of the heel pad, 0.5 cm ahead of the ankle axis.
4. Muscle sign (21:40), my error. The motors had gear 1 and received the tension as their command. In MuJoCo 2.3.7 a
   positive force on a tendon makes it longer, so all twelve muscles pushed in every time-stepped run of the evening.
   Fixed with gear -1, a guard in `animatlab_muscle.py`, and the expectation of the engine check in
   `verify_w2l_li_model.py`, which I had written with the wrong sign. Evidence: `ball_tendon.py`, `rod_muscle.py`,
   `muscle_turn.py` in the model folder. The human-leg pipeline and the earlier importers already use the correct
   sign (`run_robotbody_bpa.py` line 318, `import_virtual_walker.py` line 86, the Deng rat model).

## 7. Results of record

Static analysis on Li's body (run `li_statics_w2l_li_r2`; Li's muscle settings, AnimatLab's muscle equation; nothing
stepped forward in time). These are the numbers in section F.1.6.

- Two feet, trunk upright, feet flat: holds at every joint. Needed against available: hip 1.4 of 80.0, knee 5.1 of
  44.7, ankle 5.0 of 34.4 N m (smallest ratio 6.9). One foot: hip 3.8 of 80.0, knee 10.3 of 44.7, ankle 10.2 of
  34.4 N m (3.4).
- Standing posture: knee reading 2.5 (11.6 degrees between thigh and shank), ankle reading -6.0 (6.5 degrees
  dorsiflexion), hip flexion 5.1 degrees; weight 2.6 cm ahead of the ankle axis and 2.1 cm ahead of the heel.
- Lean with both feet flat: trunk 22.5 degrees back to 20.0 forward; from the standing posture 1.0 degree forward
  (ankle at its limit) and 1.5 back (weight passes the heel).
- Feet apart: holds up to 5 cm, none at 10 cm. Step with both feet flat: 11.67 cm between the ankles for any posture,
  9.95 cm with the weight over the soles.
- One leg: 190 of 9610 admissible postures; leg 0.3 degrees back to 3.1 forward; trunk 17.5 back to 20.0 forward.
- Ankle readings: -5 full dorsiflexion, -12.5 a right angle, -20 full plantarflexion (7.5 degrees each way).
- Sideways: nothing acts sideways. Rigid-body estimate: the weight reaches the other foot 0.38 s after lift-off and
  passes it at 0.72 s. Li's recording (`DataTool_7.txt`): step period 1.28 to 1.35 s, stance 0.75 to 0.87 s, swing
  0.43 to 0.57 s.

Model check on the rebuilt model (`verify_w2l_li_model.py`): structure, lengths, tensions, moment arms, and torques
agree with the static analysis (largest tension difference 0.000 N); the engine delivers the pull the static analysis
computes (differences at 3e-8 N m or less); one Euler step of the muscle equation agrees with a fine integration.

Files in `Code\MuJoCo_SNS\spinal\w2l_li\`: `make_w2l_li_model.py` (builder), `animatlab_muscle.py` (muscle equation,
refuses any gear but -1), `verify_w2l_li_model.py` (model check), `stand_w2l_li.py` and `run_w2l_li.py` (time
stepping), `net_ports.py` (inputs and outputs of the connectome file), `limit_give.py` and `toe_limit_test.py` (limit
tests), `dbg_stand.py`, and the evidence scripts `ball_tendon.py`, `rod_muscle.py`, `muscle_turn.py`,
`muscle_sign.py`, `muscle_ends.py`, `ankle_direction.py`.

Time stepping (legs carry the full weight, sideways rail only, constant drive, no controller):

| Check | Outcome |
|---|---|
| Every muscle at its ceiling | Ends at 0.31 s. Knees fold from 2.5 to 52 degrees, ankles reach the dorsiflexion limit, trunk tips back 31.5 degrees. The knee gets 0.5 N m of net extension against 5.1 N m needed. |
| Balanced drive from the static table | Quiet from 0.1 s to about 1.4 s (trunk within 2 mm, feet carry 0.99 to 1.00 of the weight, rail under 8 N), then leans forward and ends at 2.62 s at 35.6 degrees. Knees and hips do not move during the fall. |
| Limit test, every muscle at its ceiling in air | Model as built: knee passes its limit by 6.6 degrees, ankle by 7.6, at about 100 rad/s. MuJoCo's defaults: 84, 80, and 37 degrees (knee, ankle, hip). |

These standing checks are not curriculum stage 3. They are the prerequisite check with no controller: stage 3 as
designed (postural commands with sensory feedback) has not been run.

Unexplained: the left foot carried 63 to 65 percent of the weight while the weight point sat on the center line.

## 8. Corrections from Ben, and questions of provenance

- Feedback to the RG and PF layers. Ben: "You are incorrect to say there is no feedback to the RG and PF layers. I
  have the circuit shown in the picture." He is right about Li's circuit: his figure shows Ia, II, and Ib afferents
  (L Hip flx Ia, LH_HipZ FLX II, LH_Hip pZ Ext II, LH_Ankle Z-Planta Ib) projecting into the RG and PF blocks, and
  `spinal\WIRING_RULINGS_20260903.md` already records that afferents reach the RG and PF half-centers in the Deng
  original. What I had measured is narrower and I stated it badly: the 96-neuron, 204-synapse connectome file that my
  runner loads has 22 inputs (4 contact, 2 stimulus, 4 tonic drives, 12 Ib ports) and no Ia or II inputs
  (`net_ports.py`). I did not trace why, and I did not check it against Li's project. For stage 2 the Ia and II
  pathways have to come from Li's circuit; the picture is the reference.
- Provenance of the project file. Ben asked whether I checked git history to make sure the 2023 model is the real
  original. I had not. Checked tonight: `Neuromechanical_Models\Li Model\walk tester rearranged.aproj` was added to
  git by Connor Morrow on 2020-05-18 ("Added Two Bipedal Animatlab Models"), touched 2020-06-17, and renamed by Ben on
  2021-04-12. No commit after that shows a 2023 version. The folder also holds files dated 2023-12-19. So the file
  used as "Li's original" is, in git, a 2020 upload. Whether it is Li's real original is UNVERIFIED.
- Other W2L folders under `Neuromechanical_Models`. Ben asked whether I checked them for the same problem. For the
  muscle sign: none of them is a MuJoCo model with tendon motors except `Deng_Biarticular_Rat\Deng_Biarticular_Rat.xml`,
  which already uses gear -1. The W2L folders there (`W2L_Treadmill_FrozenRoot`, `W2L_Geometry_*`,
  `W2L_VirtualWalker_*`) are AnimatLab projects, where AnimatLab applies the tension itself, so the MuJoCo sign rule
  cannot apply; I did not open them. For the body errors (findings 1 and 2): those are errors of the MuJoCo port, not
  of AnimatLab files.
- Frame. The corrected model keeps the frame of Li's data (x forward, y lateral, z up, gravity 0 0 -9.8). Ben's ruling
  of 2026-10-27 asks new robot models for y up. Not changed until he rules.

## 9. File placement (Ben's ruling of 13 December, to be obeyed from now on)

- `Documentation\Reports and Papers\Dissertation\Bolen_Dissertation.pdf` and `Bolen_Dissertation.zip` are what Ben
  downloads from Overleaf. Agents never write them. At this moment they hold agent deliveries (PDF dated 2026-12-12
  01:25, zip dated 2026-12-11 14:39; the committed versions are older). I left them untouched because I cannot tell
  whose they are. The versions from before each delivery of 11 December are in the ignored `Archive` folder (section
  3a). Ben decides what goes there.
- Text edits go in `Final`. Figures go in `Figures`; a superseded figure moves to that chapter's `Deprecated` folder.
- Agents' in-progress builds and working copies (ZCode's and Codex's) go somewhere else.
- The rule is now also in `AGENTS.md` (Standing conventions).

Open and important: all text edits of this pass are in the working copy `Draft_ZCode_20261203`, not in `Final`. I did
not move or merge anything. Someone has to decide which tree goes to Overleaf.

## 10. Words flagged or banned, and style choices

Words:
- "Model", never "plant", for a simulated body. The section check enforces it.
- "select": flagged by Ben on 12 December; many lines were changed to "selected" or reworded, and some remain
  (`CHECKPOINT.md` item 22).
- "graded" and "suspended": flagged, not banned (Ben ruled that the glossary may say "graded").
- "pool": replaced by "fit set" in Appendix C and Chapter 4.
- "faster than real time": only in its scoped form, saying what actually runs fast.
- No registered or trademark signs; no dates or campaign provenance in dissertation prose; no machine-voiced comments
  in `.tex`.
- In Chapter 6, "I" only for Ben's own actions.
- The harness caveat is stated once, not repeated.
- Plain words, no off-topic analogies, no pet names, plain LaTeX that Overleaf accepts.

Style:
- Oxford comma, always. Minimal em-dashes.
- Modern-Robotics notation; the engineering diameter symbol (`mathabx \diameter`), never `\phi`.
- Tables are never split across pages; turn a wide one sideways (`sidewaystable`).
- Paragraphs of three sentences or more as a rule.
- Figures: undated file names for the current version, dated names for superseded ones; no run or export dates in
  artwork or captions; every directly included panel at the chapter root, ingredients in `Components`; an alt-text
  file per figure; panel letters (A) to (F) as margin labels left of each tile; Arial, 10 pt floor, colorblind-safe
  markers and line styles.
- Every number in prose traceable to a data file, a generating script, or a citation; search Zotero before writing
  that something "needs a source".
- Published Chapter 20 is protected: its prose, captions, and five figures stay unless Ben asks for a specific change.
- Build and deliver only the full dissertation; no standalone chapter PDFs.

## 11. Errors I made in this pass, so they are not repeated

About thirty, counted from my own log. The ones that cost time:

1. The 12 December analysis measured the sole at the foot box instead of the heel pad (18-minute rerun).
2. The model check's expected sign was wrong, so it passed while the muscles pushed.
3. The muscle motors were wired with the wrong sign (void: two standing runs and the limit numbers quoted at 20:15).
4. A first one-muscle test placed the model with its legs under the ground plane; the contact solver kicked the legs
   and the result was void.
5. A diagnostic printed the foot's pitch with the wrong label (toes up printed as toes down) and sent the sign hunt in
   circles.
6. The standing rail was written wrong twice (roll about the wrong axis; velocities read in the trunk's own axes); two
   runs were void.
7. The runner's foot load took the raw contact number and counted any left-side body part, and printed a negative load.
8. The first version of the limit test had five errors; the first version of the stage runner had nine.
9. Smaller ones: a dropped colon in a patch (relaunch), a broken XML comment in the builder, wrong attribute names and
   filters in several evidence scripts (about eight failed runs), an unclosed parenthesis after an edit.

## 12. Decisions waiting for Ben

1. Open item 29: whether the existing W2L results stay in the dissertation as results on the port, with their model
   differences stated, or are replaced by results on the corrected model once stages 1 to 5 are run.
2. Open item 30: how a motor-neuron voltage on the toolbox's 0 to 5 mV scale enters AnimatLab's stimulus curve
   (affine map on two anchors, or activation = V / 5 mV times Li's ceiling).
3. Open item 31: what follows the standing result (a start posture with the ankle away from its limit, stage 3 as
   designed, or both).
4. The model frame (section 8).
5. Which tree is the source of record (section 9).
6. Whether the project file of 2020 provenance is the one to use (section 8).

## 13. Next steps, in order

1. Read this file and `Notes\zcode_pass_20261212\CHECKPOINT.md`; read `D:\temp\w2l_li_muscles_20261213\GOAL.md` on
   easteregg2 for the preregistrations as written.
2. Get Ben's rulings for section 12; do not park the work on them again. Where a ruling is missing, state the choice
   made and continue.
3. On easteregg2 only: `D:\Anaconda\envs\myo\python.exe -I make_w2l_li_model.py` in `Code\MuJoCo_SNS\spinal\w2l_li\`
   rebuilds the model; `verify_w2l_li_model.py <out> <li_statics_w2l_li_r2\results.json> <T1_muscles.csv>
   <w2l_ground.xml>` rechecks it. Before any time-stepped result, run `muscle_turn.py <static run folder>` and confirm
   every muscle shortens and turns its joint the anatomical way.
4. Bring the Ia and II pathways from Li's circuit into the network the runner loads, then run stage 1 (in air,
   deafferented), stage 2, stage 3, stages 4 and 5, each preregistered with numbers in `GOAL.md` before the run, with
   `run_w2l_li.py` and `stand_w2l_li.py`.
5. Redo the FSA on the corrected model, and update Appendix F from the new runs with every changed number listed.
