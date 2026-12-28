# AGENTS.md — Standing context for AI coding sessions in Bipedal_Robot

**Submission and cleanup checkpoint, 2026-12-16:** The dissertation has been
submitted; scientific and prose revisions are closed. Ben permits formatting
corrections only. The three official PDF/source records are in
`Documentation/Reports and Papers/Dissertation/Submissions/`: committee October 27,
ETD November 23, and ETD December 16. Their SHA-256 manifest identifies the exact
files. `Final` is the sole retained working source tree. Old instructions below
to preserve or restore ProofFinal and superseded working proofs are historical;
do not recreate those deleted drafts. Keep standalone FSA research documents,
simulation data, and editable figure inputs. See
`Documentation/Project_Digests/dissertation_hygiene_20261216/README.md` for deletion
records, preserved evidence, external campaigns, and defense-deck backup status.
The root PDF/ZIP downloads were retained pending Ben's abstract-file disposition;
do not mistake them for the immutable December submission record.

**Retention clarification, 2026-12-18:** Permanently keep the v34a defense PPTX;
a cloud backup is not permission to delete it. Keep existing README files in all
folders and subfolders. Remove empty repository directories on both machines,
excluding Git metadata and junctions. Retain knee-torque journal work beyond the
dissertation citations: reverse-pulley optimization, packaging studies, routing
runs, Blender scenes, CAD, raw measurements, and paper figure sources. Entry point:
`Documentation/Reports and Papers/Knee_Torque_Test/README.md`. The named
`tmp/paper_bridge` research directory is protected despite the general tmp rule.
The standalone FSA example now lives in `Documentation/Research Notes/FSA_Worked_Example`;
it does not require retaining the old Draft_ZCode dissertation tree. The submission
ZIP contains the FSA methods and example, but not those complete standalone files.

Loaded automatically at session start. Keep it current; keep it lean.
**Cleaned 2026-10-18 at Ben's mandate** (he ruled the stale results, old mat-file
narratives, incorrect Xi values, HX711 detail, and old neuromechanics campaign logs
were confusing sessions). Everything cut is preserved verbatim in this file's git
history (diff against any pre-2026-10-18 revision) and in the referenced reports:
`Code\MuJoCo_SNS\spinal\DESIGN.md` (spinal stack history), `spinal\reports_*\`
(per-campaign reports), `Dig_out\` logs.

## Machines

**Machine-ID guard: check `hostname` FIRST and read only that machine's bullet.**
Paths in the wrong machine's bullet do not exist elsewhere — that is a different
machine, NOT staleness.

- **EB475WS4 (desktop, this repo at `D:\Github\Bipedal_Robot`)** — 12 logical cores,
  32 GB RAM (not a heavy-runs box; cap `parpool` ~6–8). Anaconda base
  `C:\ProgramData\anaconda3` (NOT writable). Spinal SNS env = **`myo`** at
  `C:\Users\Ben Bolen\.conda\envs\myo\python.exe` (py3.10.21, numpy 1.22.4 — scipy
  1.9.3 needs the 1.22 ABI, mujoco 2.3.7, sns-toolbox 1.5.2, optuna 5.0.0, torch cpu,
  matplotlib 3.7.5). Second env `MyoSuite` (py3.9, mujoco 3.1.2) at
  `D:\Users\Ben Bolen\.anaconda3\envs\MyoSuite`. **No git CLI on PATH** — use GitHub
  Desktop's bundled git: `C:\Users\Ben Bolen\AppData\Local\GitHubDesktop\app-*\
  resources\app\git\cmd\git.exe` (glob the app-* version; works for log/diff/show).
  **Inline `python -c "multi-line"` gets EATEN by this shell — write script files.**
  MATLAB R2025a U1 at `D:\Program Files\MATLAB\R2025a` (on PATH; Optimization,
  Simulink, and gamultiobj/surrogateopt/patternsearch verified RUNNING headless;
  `license('test')` is unreliable here — trust a runtime test). **Simscape Multibody
  `smimport` is BLOCKED** (license server reserves all SimMechanics seats) — the
  URDF→smimport route runs on the laptop, not here. SOLIDWORKS 2025 SP3 at
  `D:\Program Files\SOLIDWORKS Corp` (SW2URDF add-in registered; SW COM fixed
  per-user after the C:-drive rebuild — real CLSID path in HKCU, pywin32 pip-installed
  in `myo`). MiKTeX user-scope at `D:\MiKTeX` (pdflatex
  `D:\MiKTeX\miktex\bin\x64`, on user PATH; all-users install staged at
  `D:\temp\miktex_setup\elevated_install2.ps1` if ever wanted). AnimatLab headless
  runs here: `D:\Program Files (x86)\NeuroRobotic Technologies\AnimatLab\bin\
  AnimatSimulator.exe`. SCONE 2.4.4 at `C:\Program Files\SCONE` (Hyfydy trial
  licensed through 2026-10-24).
- **DESKTOP-5Q16KE9 (laptop, main workstation)** — repos under
  `C:\Users\Ben\Documents\GitHub\` (no D: drive). MATLAB R2025b, SOLIDWORKS 2025
  SP4.1. Conda `C:\Users\Ben\.anaconda3`; SNS env `myoconv`
  (`C:\Users\Ben\.anaconda3\envs\myoconv\python.exe`, py3.10.21, mujoco 2.3.7,
  sns-toolbox 1.5.2, myoconverter editable). **MuJoCo↔Simulink bridge BUILT + PROVEN
  here** (R2025b; rebuild driver `mujoco_bridge\matlab\laptop_build_bridge.m`).
  **Simscape Multibody license WORKS here for smimport AND hand-built models** —
  Ben's cylinder-elbow and CAD-import work belongs on this machine. Modest hardware
  (6 cores, 16 GB) — cap `parpool` at 6. Not SSH-set-up (as of 2026-09-28).
- **easteregg2 (heavy box, 10 cores, 128 GB RAM)** — repos under `D:\GitHub\`.
  **Heavy parallel optimization runs belong here.** Python = Anaconda at `D:\Anaconda`,
  NOT on PATH (bare `python` = Microsoft-Store stub): call
  `D:\Anaconda\envs\myo\python.exe` (py3.10.21, mujoco 2.3.7, sns-toolbox 1.5.2,
  opensim 4.4.1, optuna 5.0.0 — shared `optuna_walk.db` schema-matched with EB475WS4).
  **git CLI 2.54 on PATH** (unlike EB475WS4). SSH-reachable from the other lab
  machines (aliases `easteregg2` / `eb475ws4`; setup details machine-local only —
  this repo is PUBLIC). MATLAB R2025a. Ghostscript at `D:\Anaconda\envs\gs\Library\bin`.
- Custom skills are version-controlled in the `ZCode_Skills` repo (EB475WS4:
  `C:\Users\Ben Bolen\Documents\GitHub\ZCode_Skills`; easteregg2: same path — moved
  there 2026-10-17 from `D:\GitHub\ZCode_Skills` at Ben's request, junctions
  repointed, git history intact at 62b9ef7; laptop: `Documents\GitHub\ZCode_Skills`). On EB475WS4
  `C:\Users\Ben Bolen\.zcode\skills\` holds directory junctions into that repo
  (animatlab, latex-overleaf, matlab, mujoco, neuroscience, opensim, python,
  sns-toolbox, solidworks, scone, dissertation). easteregg2 uses the same junction
  pattern at `C:\Users\Ben Bolen\.agents\skills\`. Edit the repo copy; Ben commits.

## Project purpose (priority order)

**Ben's prose rules:** Oxford comma, always. Call the simulated bodies **models**
(human model, W2L robot model) — never "plants". Minimal em-dashes.

1. **Dissertation first.** Deadline: **2026-10-28 9:00 am Pacific, advisor/committee review copy** (Ben's correction). Defense scheduled 2026-11-06. Edit and build `Dissertation/Final/main.tex` and its chapter and support files. `Dissertation/ProofFinal` preserves the LaTeX sources for Ben’s submission draft. Reproduce that draft from `Bolen_Dissertation-Draft_Submission.zip`, which includes its original figures. Revisions use the sibling `Figures` tree and the root `Bolen_Dissertation.pdf` and `Bolen_Dissertation.zip` deliveries. The October committee review is recorded in `Notes\committee_revision_20261027\REVIEW_REPORT.md` and `EASTEREGG2_HANDOFF.md`. Superseded Notes sources, staging folders, and builds are preserved in Dissertation/Archive. Never restore an archived tree over the working copy without reconciling it.
   Current LaTeX source in `Documentation\Reports and Papers\Dissertation\Final\`
   (+ sibling `Figures\<chapter>\` trees). Each chapter, including 95-AppendixD and 96-AppendixE, owns its figures. Chapter figure-folder roots contain active figures only; ingredients go in Components and superseded assets in Deprecated. Every directly included panel also belongs at the chapter root; no active includegraphics may use Components. Live Overleaf was repaired and verified at Errors 0 / Warnings 0 (301 pages); local proof is 300 pages. See the current review report for bounded audit coverage and remaining provenance checks. Do not reintroduce the rejected graphical abstract or split the combined extensor Figure 4.10. Ben rejected the added measurement-uncertainty task. **Published Chapter 20-muscles is protected:** retain its supplied-ZIP prose, captions, and five figures unless Ben explicitly requests a specific change. All eight active graphic files belong directly in Figures/20-muscles; do not move these active panels into Components. Chapter 50 uses the cropped, annotated sadb_bubble.pdf; preserve its six callouts and app-functionality explanation. Chapter 70's active bpa_construction.pdf and bpa_exploded_cutaway.pdf also belong at the chapter-folder root. Topic-chapter structure per the advisor's
   C12 directive: 10-introduction, 15-background, 20-muscles (Ben's Actuators 15(5):230
   paper), 30-torque (WIP manuscript bolen_isometric_2025), 50-database, 60-sns
   (tools-framed), 70-overall ("Discussion"), 80-conclusion, appendices 92/93/94/95/96; no
   ankle chapter. Chapters 3+ carry Methods/Results/Discussion sections.
   **In any dissertation session, FIRST read** the `dissertation` skill, then
   `Notes\revision_campaign_20261015\BEN_TODO.md`, `Notes\DISS_STATUS.md`, the newest
   `Documentation\Project_Digests\digest_*.md`, and the campaign folder
   (`style-contract.md`, `RULINGS_20261016.md`, `SNS_DISCUSSION_REDESIGN_20261017.md`,
   `FLOW_REVIEW_20261017.md`, `CAMPAIGN_REPORT.md`). Notation: Cxx/Txx/Rxx = advisor
   comment threads / tracked changes / resolved, all in `CHATGPT_REPORT.md` — gloss
   them for Ben. Standing rules: execute Ben's directives VERBATIM; no silent
   deletions or number changes (flag everything); every revision pass ends with a
   clean build (MiKTeX pdflatex full path, fresh `build_*` dir, bibtex with absolute
   BIBINPUTS/BSTINPUTS) + a per-directive compliance check with line evidence;
   NEVER round-trip thesis.bib through default-encoding PowerShell (Latin-1 byte-safe
   only — legacy Zotero mojibake); no machine-voiced comments in .tex; no dates or
   campaign provenance in prose; Modern-Robotics notation; engineering diameter
   symbol (`mathabx \diameter`), never `\phi`; "faster than real time" is an approved,
   literature-supported claim ONLY in its scoped form (what actually runs fast);
   minimal AI self-narration in repo docs. Campaign artifacts in
   `Notes\revision_campaign_20261015\`; defense-deck pipeline in
   `Dissertation\Defense\deck_builder\`.
   **2026-10-17/18 pass (this campaign):** journal-register writing pass over all
   chapters + FLOW_REVIEW TOP-10 fixes landed; open rulings applied (χ4 named in the
   Discussion, SADb naming aligned, "pool"→"fit set" in App. C + Ch. 4, stale
   commented numbers removed, easteregg2 wean results folded into chs. 6–7 — see
   the spinal section below for those numbers); failed torque figures regenerated
   (`*_r2.png`) + OpenSim-model isometric render staged in `Figures\30-torque\`
   (Ben dispositions wiring); Overleaf re-push staged. Verification build of record:
   ProofFinal `build_r7` (or the latest build_r* the campaign reports).
   **DISSERTATION EDITOR PICKUP (Ben, 2026-10-23):** the flexor 20 mm
   three-panel validation figure is in the torque paper (fig:Flx20mm,
   `Knee_Torque_Test\ProofFinal\Main.tex` ~p.30; single MATLAB figure with
   drawn-in (A)/(B)/(C) margin letters per the FlxPin_group convention —
   counts as ONE figure float: `Knee_Torque_Test\Figures\Flx20mm_56cm
   .eps/.pdf` + eps-converted cache; generator `tmp\paper_bridge\figscripts\
   gen_Flx20mm_3panel_20261023.m`). Place the same figure in diss
   ch. 30-torque (flexor physical validation) with the paper's caption
   numbers of record: 15 measured points −119..+5°, meet-or-exceed human
   BFSH everywhere, margins +0.42 N·m (@−105°) to +17.0 N·m (@−14°).
2. Design and control of bipedal humanoid robot legs with artificial muscles
   (PAMs/BPAs) controlled by a synthetic nervous system. Lab: AARL, PSU.
3. **Xi-correction-factor program** — the design factors χ0–χ3 (candidate χ4) that
   remove the rigid-body idealization from the BPA joint-torque model.
   **Values of record = the dissertation's Appendix C** (Chapter 4 table `tab:AdoptedXi` and Appendix C table
   `tab:app_opt_bounds`) and Chapter 4's adopted set — read those, NOT older numbers
   from git history or retired mats. Identification: `gamultiobj` Pareto fronts +
   holdout validation (the surrogate-vs-gamultiobj question is settled: gamultiobj for
   identification, surrogateopt+patternsearch for route redesign). One (χ1,χ2) pair
   shared across flexor and extensor configurations (advisor requirement, enforced).
   Open: a hip-frame second bracket on the flexor route (unit direction + stiffness
   projected on the force path), final 20 mm torque sweeps (Ben is machining/assembling
   the final parts), Routing27 v2 route-builder crash (12/27 actuators — lumbar +
   distal foot; post-defense).
4. **Mesh_Optimization rework** (`Opt_run.m` flexor / `Opt_run_Ext.m` extensor, with
   Morrow): redesign mechanics so each configuration (2× 20 mm BPAs per route) meets
   or exceeds the magnitude of select human monoarticular muscles over the knee RoM.
   Human torque/moment-arm targets from OpenSim (Gait2392; `OpenSim_Vasti_Results.txt`,
   `OpenSim_Bifem_Results.txt`). Results in `Mesh_Optimization\Results\`; the cam
   extensor design of record = `Vas_Pam_20mm_Result_cam_20261014_0416.mat` (min margin
   +30.83% vs required envelope, +39.77% vs plain target; pressure 269–507 kPa; bend
   radius 96.9 mm; clearance 43.1 mm; moment arm 59.4–102.8 mm). Plots must be
   journal-ready (Tol palette from `Code\Matlab\Colors.m`, Arial, 10 pt floor,
   CVD-safe markers AND line styles — never hue/dash alone, alt-text file per figure).
5. Run tests on the human leg; show predictions from 4 meet or exceed human torque
   values. First extensor 20 mm points: ExtTest_1_01 (1.163 / 7.849 / 23.437 N·m at
   10°/11°/10°, hung loads 3.7/25.2/76 N, 388.5/388/592 kPa); full sweeps pending
   hardware.

## Directory map

- `Code\Matlab\Mesh_Optimization\` — active optimization workspace (Routing27 v1/v2,
  ExtCam solver set: `Opt_run_ExtCam.m`, `objective_/nonlcon_/camToExtDesign_/
  buildDistalRingLocation_ *20mm.m`, `save_cam_result_20261014.m`).
  Pulley transmission sweep directive of record (Ben, 2026-10-21):
  `PULLEY_SWEEP_DIRECTIVE_20261021.md` — next campaign sweeps nBPA {1,2,3} ×
  tackle line parts {1,2,3}, sizes re-solved per configuration; moving-via
  deflections calculated from the BPA origin with the tackle's increased
  internal force; bowden branch gets packaging space + bracket deflection at
  aluminum/CroMoly stiffness.
- `Code\Matlab\Functions\`, `Code\Matlab\Robot_Data\` — shared helpers; MonoPam
  classes/data. `Code\Matlab\Human_Data\`, `Code\Matlab\Bone_Mesh_Plots\` — human/bone
  data and plotting. `Code\Matlab\minimizers\`, `Code\Matlab\Previous Optimization
  Code\` — legacy; don't build on.
- `Code\Matlab\HX711 v3.0\HX711 v3.0\` — the HX711/BPA load-cell app, and the ONLY
  home of it. **Live app = `HX711_BPA.m`**, a programmatic uifigure class; launch via
  `Start_HX711_BPA` from anywhere (the launcher addpaths its own folder). Calibration:
  original Tare→Scale-Factor flow or known-factor entry; a TARE UPDATES ONLY THE ZERO
  OFFSET, never the scale factor. PID pressure controller + step-test cal on the
  Pressure Ctrl tab. Factors persist in `hx711_bpa_last_cal.mat` next to the app
  (gitignored). Offline self-test: `test_HX711_BPA_offline` (hardware-free, run after
  pulling). Full detail, workflows, and the firmware notes live in
  `README_HX711_BPA.md` — read that, not this file. Companion DAQ firmware:
  `Testing_Data\2026_06_Festo\ValveDataAcquisition\ValveDataAcquisition.ino`
  (5-column output; sketch must match the app version).
- `Code\MuJoCo_SNS\` — MuJoCo + SNS-Toolbox pipeline (see its README.md): custom BPA
  muscle (`bpa_muscle.py`, port of the Festo force model), MuJoCo glue,
  `add_bpa_to_mjcf.py`. Converted models in
  `Solid_Models\OpenSim\Gait2392_Robotbody\mjc\`; `gait2392_robot.osim` there is
  GENERATED by `repair_robotbody_muscles.py` — don't hand-edit it.
  - **`spinal\` — the spinal-cord network stack. Full history + gotcha archive:
    `spinal\DESIGN.md` (read before touching runner.py / build_network.py /
    params.py). Per-campaign reports: `spinal\reports_2026{0923,0924,0925,1016}\`.**
    The stack: two-level RG+PF SNS networks (410-neuron production build: 92 MN
    pools + Ia/II/Ib afferents, per-leg RG half-centers, phase-shifted PF groups,
    stance-gated Ib load sharing, static-opt standing posture bias) coupled to the
    converted MuJoCo model at a **2 ms neural step = physics step**, forces from the
    BPA model inside the loop. Entry points: `runner.py` (stand→walk→stand; flags
    `--eval --fitted --bestN --view --scope --vest ...`; `HowToRunCode.md` for
    Spyder), `check_rhythm.py`, `audit_signs.py` (run DYNAMICALLY), `kine_ref.py`
    (acceptance metric), `optuna_walk.py` + `_curriculum*.py` family (dbs
    `optuna_walk.db`, `optuna_w2lvar.db`, `optuna_syn6.db`).
    **Contracts that MUST hold:** default build census (410, 376, 1186) + the
    bit-exact anchor eval **−161.56754173676563** (flavor: s3k stage-4 full_rules=0
    under current physics; the −160.23/−148.69 older baselines do NOT reproduce —
    stage renumber + left-ref fix moved them; do not conflate). Conditional topology:
    new neurons are built only when their gain > 0. JSON RULE: every params.G knob a
    study uses is saved in the winner json AND has an `if key in best` loader branch.
    Basin gate on finalists (±1% on every scalar; closed-loop form for tuned
    walkers). Anti-lottery: per-term diagnostics per trial + gain-sensitivity probe
    + wean ladder as the structural test. Frozen/NaN runs never count as walking.
    **BLAS/summation-order nondeterminism is real** and tuned nets sit near
    bifurcations — verify wean/rung winners in a FRESH process before believing them;
    in-process vs CLI contexts can land on different attractors with identical config.
    Production configs (censuses): `s3k` lineage (410/376/1186), `w2lvar`
    (888/382/7866), `syn6` (794/382/3033), plus spiking mirrors
    (`build_network_spiking.py`, env-selector, MN layer stays graded) and the
    AARL_NET selector for variants. **v10-era `--fitted --bestN` winners no longer
    walk under current physics — only s3*-lineage winners are current.**
    **Results of record (2026-10-16/17 wean campaign, reports_20261016\):** HUMAN
    model: feedback re-tuned at drive scale 0.381 → kine **−145.07** (10+10 cycles,
    duty 0.71/0.65, basin 8/8; `wean_human\round8_best3.json`); wean ladder holds
    bilateral stepping at EVERY supplementary hand-drive scale down to **0.0**
    (8+11 cycles, −157.07; un-retuned config dies below 0.85). **Scope correction
    2026-11-04:** `wean_tune_20261016.py` retains shared DRIVE=2.0773198435110425;
    only the added left/right alpha/gamma channels are scaled. This is not zero
    total descending drive or proof of feedback-only stepping. Generalizes across Ong
    references (−159.66 @ 0.75 m/s …); still in-place under the support rig, no
    forward progression; two lottery weights reported (toe_rge, phase_reset_f —
    removal does not degrade). ROBOT (W2L): L/R split drive + tuned feedback →
    antiphase progression 0.0662 m/s, +1.718 m/30 s, 25/23 cycles, drive weaned to
    0.60, basin 12/12 (`w2l_wean\w2l_wean_best_params.json`); below 0.60 dies;
    harness NOT weaned; duty below the strict walking gate. **No harness-free walking
    anywhere in the program's records — state it exactly that way.**
    `spinal\gait_refs\*.npz` — the 43-cycle locomotion reference library (Arnold
    running 8 subj × 4 speeds; Ong walking 0.5–2.0 m/s + self-selected, drop
    `ong_selfsel_Init200`'s degenerate left cycle if sampled; Falisse predicted
    walking) — this is "the many-subject IK references" (staging history:
    `D:\temp\gait_lib_staging`, source thumb drive `F:\Biomechanics data`).
    Knee convention: **flexion NEGATIVE** (converter preserved OpenSim's), joint
    ships `limited="false"` pre-patch. `spinal_run.npz`/`spinal_run.png` get
    overwritten by evals — redirect via AARL_NPZ or git-restore.
    Tools around it: `connectome_block_editor.html` (v3.3, self-contained —
    templates EMBEDDED; Ben's exports land in
    `Neuromechanical_Models\Mujoco_SNS_models\` — look there first; localStorage is
    per-origin: clean TEST_* artifacts after agent testing), `neuro_scope.py`,
    `draw_circuit.py`, `basin_gate.py`/`basin_closed_*.py`, `synergy_model.py` +
    `synergy_basis.npz`. `spinal\replication\` — Shevtsova/Shinohara/Rybak
    circuit-rule translations (per-edge citations; NOT built/verified as running
    models — the dissertation says so honestly). `spinal\w2l_cpg\` (Ben's
    contact-driven bilateral CPG in SNS, 95n/208syn — 91 is stale; W2L_SMOKE gate)
    and `spinal\w2l_mujoco\` (W2L .aproj→MJCF, `w2l_mjcf_fixed.xml`; canonical CLI
    knobs amp=1.5 pulse=0.5 ibnA=1.0; the AnimatLab originals run under a VIRTUAL
    WALKER (WalkingPath body) — harness march is the walker analog, free standing is
    structurally impossible for that geometry). L/R drive knobs (2026-10-16):
    alpha_l/gamma_l/alpha_r/gamma_r, default-0, default-off = bit-identical
    (`drive_defaults_gate.py`). MuJoCo fidelity ruling: keep 2.3.7/implicitfast/2 ms
    through the dissertation; Hyfydy (m2012fast elastic tendon, Hunt-Crossley
    contact, PSEM-TW integrator, ~95× RT) is the post-deadline engine option.
- `Code\Arduino\`, `Code\Festo\` — embedded/valve hardware code.
- `Code\Hardware\walker_io\` — Python walker IO stack (Orin daemon, lab console,
  valves, sensors, afferents; README inside). Belongs with the hardware code after
  the reorg below.
- `tmp\` — session scratch at repo root; disposable by convention.
- **POST-DEFENSE REORG PLAN (Ben, 2026-09-30 — execute only after submission; run
  the repo-hygiene refs-impact protocol first):** consolidate SCONE, AnimatLab,
  SNS_Simscape, and SNS-toolbox model content under `Neuromechanical_Models\`;
  organize `spinal\`'s loose files internally; move `walker_io` next to the other
  hardware code.
- **Xi1/Xi2 semantics (Ben, 2026-09-07):** *effective system-stiffness parameters*,
  not literal bracket beam stiffness — the fitted compliance lumps bracket,
  fixtures, and the test-stand cable winch. Don't over-interpret structurally.
  **CV-mat fold bookkeeping (Ben, 2026-10-18 — read before quoting any
  "validation" test):** in the pinned-knee front mats' `filtered_results`, the
  leading columns are the fold's held-out (validation) test indices.
  Flexor `minimizeFlxPin10_results.mat`: columns 2–3 = the two validation tests;
  "noT3" means the 47 cm test was NOT evaluated in those runs at all — the folds
  live on the other four tests (2 held, 2 trained). Adopted flexor pick row 77:
  validation {46 cm, 40 cm-tendon}, training {48 cm, 41 cm}. Extensor
  `minimizeExt10mmX3_results.mat` (`holdCols=[2 3 4]`): columns 2–4 = the three
  held-out tests of that member's fold over the six used tests; the 42 cm and
  48 cm tests were never used (bracket shift on those early tests). Adopted
  extensor pick row 32:
  validation {40, 40-tendon, 47 cm}, training {43, 43-tendon, 46 cm} — 3
  training / 3 validation / 3 not-used (42, 42-tendon, 48 cm) over the nine
  (Ben, 2026-10-18). Flexor: 2 training / 2 validation / 1 not-used (47 cm).
  The mats' own
  `PICK` fields are legacy — the picks of record are what
  `buildKneeFlexorContext20mm.m` (77) and `buildKneeExtContext20mm.m` (32) load.
  Bracket reference points are Ben's CAD interpretation choices (current: flexor
  insertion Pbri, flexor origin Pbr2 (pinned-flexor only), extensor Pbr — exact
  values in Appendix C of the dissertation and the evaluator headers). Frame
  convention (1- vs 2-rotation) is provably irrelevant for y-symmetric K=[a,b,a]
  arrays; the per-convention K-orderings are Ben's structural preference, carried
  not derived. The pinned-flexor data cannot uniquely determine the stiffness pair
  (flat likelihood valley) — the adopted pair was selected by the external
  requirement that both redesign configurations meet the 5% overshoot target.
- `Testing_Data\` — **important.** `2022_02_Festo\` = the Xi-minimizer family.
  **Evaluator of record: `minimizeFlxPin.m`** (full two-bracket mechanics; MIXED
  convention since 2026-09-13: insertion/tibia bracket one-rotation pitch-only frame
  K=[X1,X2,X1], origin/hip bracket two-rotation K2=[X1,X1,X2]; +5.3° encoder offset
  on kf(3); env `FLX_T5_YMM` for the test-5 insertion-bracket y-shift).
  **Pinned-knee records of record (Ben, 2026-10-18): `minimizeFlxPin10_results.mat`
  (flexor front, row 77 pick) and `minimizeExt10mmX3_results.mat` (extensor front,
  row 32 pick, pair-locked; verified 2026-10-18 to carry the same fronts, picks,
  LOCKSRC, and baselineScores as the dated duplicates). Ben will DELETE the other
  pinned-knee result mats to save space — never build on or resurrect them.**
  `minimizeFlxPin2brk.m` and the other legacy evaluators are STALE — do not re-run
  as-is. Harnesses follow Ben's Collect/Dig scheme (`Dig_*` analyze existing mats,
  `Collect_*` run sweeps; logs/outputs in `2022_02_Festo\Dig_out\`). Extensor
  identification used tests {1,2,5,6,7,8} of nine: adopted fold fitting {5,6,7},
  validation {1,2,8}; tests 3/4/9 (42, 42-tendon, 48 cm) not used — the attachment
  bracket shifted during those early tests. Subfolders Flx/Ext × sizes are
  needed only by certain plotters — add to path transiently and REMOVE afterward.
  `2026_06_Festo\` — long raw files summarized in
  `Results_table_10mm_pinned.xlsx` and `Results_table_20mm.xlsx` (read the tabs, not
  the raw files). 20 mm data-entry tabs `ExtTest20mm_1` + `FlxTest20mm_51cm`;
  measured-torque and pressure back-calculation sections live in
  `Knee_Flexor_Data_20mm.m` / `Knee_Extensor_20mm.m` — UPDATE the d/ang
  reaction-point constants after rig measurement before trusting measured torque.
  **LC-angle convention (Ben, 2026-10-04, authoritative for ALL new tests): the
  load-cell angle is measured FROM THE TIBIA AXIS — torque about t1 =
  F·sin(LC+0.83°)·d; all new consumers convert with 90−LC before the adjoint
  transform. The 2022-era arrays used the OLD convention — do not mix.** Also holds
  the BPA force/pressure characterization structures (some from Muscle_Sensory).
- `Solid_Models\Biomimetics_2022-Knee_Test\` — knee test setup CAD/STLs/point
  clouds. `Solid_Models\OpenSim\Gait2392_Robotbody\` — human reference models.
  Provenance: `ConnorBipedal.osim` (+_Adjusted variants) = Ben's untouched
  master's-era robot (Connor Morrow, 2020); `gait2392_robotbody.osim` = the
  2026-evolved copy (LEFT-leg reference model; right leg carries the custom paths).
  `ConnorBipedal_symmetric.osim` and `gait2327.osim` are GENERATED (mirror /
  XML-surgery scripts) — regenerate, don't hand-edit. MyoConverter outputs are
  regenerable (~116 MB, gitignored) — rebuild with MyoConverter, don't restore from
  git. Bone geometry for packaging: `Code\Matlab\Bone_Mesh_Plots\Open_Sim_Bone_
  Geometry\` point clouds + MyoConverter STLs. Master's data thumb drive =
  `D:\Bipedal humanoid` (on machines that have it).
- `Documentation\Reports and Papers\` — papers; `Dissertation\` = priority 1.
  `Documentation\Research Notes\` — lit reviews with V/L/U provenance tags.
- `Neuromechanical_Models\` — AnimatLab CPG walker models + Ben's connectome
  exports (his downloads land in `Mujoco_SNS_models\`). The instrumented phase-1
  file is `Biped_2xCPG_wSubs\walk new new tester added 2 axis_phase1.asim`; a fresh
  standalone export exists (2026-09-09). The .aproj is mid-surgery (bilateral RH
  wiring, biarticulars added; reorganized model latches under tonic drive —
  conductance tuning is the active step; no locomotor claim beyond verified
  assembly). Canonical connectome: `ben_connectome_canonical.json` (110n/216e).
  Wiring rulings of record (incl. the CORRECTED Deng audit: afferents DO reach
  the RG/PF half-centers in the Deng original — retraction of the earlier "zero
  afferents" claim, Ben-verified 2026-10-03): `spinal\WIRING_RULINGS_20260903.md`.
  Latch lesson: Deng-style persistent-Na half-centers need tau_h FIXED (voltage-
  dependent tau_h quenches burst termination; `spinal\deng_cpg_ode.py`,
  `_tau_h_check.py`). AnimatLab-vs-SNS_Library synapse saturation conventions are
  OPPOSITE — keep straight when porting.
  `SNS_Simscape\` — the Simulink SNS block library (12+3 blocks; README inside;
  MuJoCo bridge proven on the laptop).

## Standing conventions

- Build and inspect manuscript PDFs locally for revision checks. Access Overleaf only when Ben requests live work. Download a PDF or source ZIP only when he requests a local copy, save it once under the existing filename, and stop on a blocked download. Reuse a local build folder for verification and clear temporary proofs afterward.

- Use undated filenames for dissertation figures and their alt text. Keep run and export dates out of the artwork and captions. Build and deliver only the full dissertation. Ben has retired the standalone Chapter 6 PDFs and reading packets.

- For dissertation prose revisions, use the historical feedback in
  `Documentation/Reports and Papers/Dissertation/Notes/advisor_feedback_history/README.md`
  and run its `review.py` on the current chapters. Record the marked historical example,
  the current passage, and what the revised wording lets a reader answer. Keep actual
  advisor deductions and local readiness scores distinct. Reopen a prior judgment
  when fresh feedback repeats the concern. Silence earns no credit.

- **Robot anatomical frame (Ben, 2026-10-27): x anterior, y superior, z right,
  matching OpenSim/ISB. New MuJoCo robot models use gravity [0,-9.81,0] and a
  y-up ground plane. Normalize CAD assembly placement through the pelvis datum;
  never reinterpret an arbitrary assembly rotation as anatomical axes. Older
  converted model baselines may use z-up and require explicit frame adapters.
  AH001 lumbar joint is ball-and-socket with a rigid 0.25 m spine, not a hinge.**
- Execute Ben's directives verbatim; ambiguities get asked, not inferred. Every
  revision pass ends with verification + a per-directive compliance check.
- No silent deletions or number changes anywhere in the dissertation; every number
  in prose traceable to a Testing_Data file, a generating script/mat, or a citation.
- Ben commits via GitHub Desktop; agents leave the working tree clean for him and
  say what to commit. NO commits/pushes by agents unless Ben says so.
- **Where dissertation files go (Ben, 2026-12-13):** `Documentation\Reports and
  Papers\Dissertation\Bolen_Dissertation.pdf` and `Bolen_Dissertation.zip` are what Ben
  downloads from Overleaf. Agents never write them. Text edits go in `Final`; figures
  go in `Figures`, and a superseded figure moves to that chapter's `Deprecated`
  folder. Agents' in-progress builds and working copies (ZCode's and Codex's) go
  somewhere else. This supersedes the older notes above about agents refreshing the
  root delivery PDF and zip.
- This repo is PUBLIC — never put credentials, license details, or SSH setup here.

## Latest dissertation checkpoint (2026-10-28)
Current details: Documentation/Reports and Papers/Dissertation/Notes/committee_revision_20261027/REVIEW_REPORT.md and NARRATIVE_REVISION_20261028.md. Published Chapter 20 is protected. Live sources synchronized; dissertation 299 pages, paper 34 plus 11 supplement. Both compile without errors. ProofFinal contains source/support files and chapters only. Ben authorizes resolving verified completed comments; 26 resolved so far, remaining comments require individual verification. Do not accept tracked changes indiscriminately. No agent commits/pushes. Historical handoffs/page counts are superseded by these records.

## Final live comment status (2026-10-28)
Dangling-comment cleanup completed: torque paper zero open comments; dissertation one open motor-schematic square-position issue. Eighty-six additional threads resolved after the previous 26. The historical 23 October 11:28 question anchor was recovered in the rewritten SNS Discussion and resolved. See CHATGPT_REPORT.md and Archive/reconciliation_20261028/comment_cleanup_final_20261028.json. Tracked changes remain separate; no blanket acceptance. No manuscript text or numerical changes during this comment-only pass. Ben already pushed before these latest documentation updates.

## Active publication pass checkpoint
Local 2026-10-28 publication audits/builds completed; verified ZCode vastus-medialis placement example/schematic still pending. Read Documentation/Reports and Papers/Dissertation/Notes/committee_revision_20261027/PUBLICATION_VERIFICATION_20261028.md for the current results and explicit numerical-change record. PUBLICATION_SESSION_PICKUP_20261028.md is the earlier pickup. New authoritative downloads preserved in Archive/publication_pass_20261028; working ProofFinal now carries later local revisions: DO NOT re-extract over them. Figure legends, coefficient audit, local visual checks, and delivery completed (302-page dissertation; 32-page paper plus 10-page supplement). Live Overleaf has not been uploaded. ZCode vastus medialis request is Knee_Torque_Test/ZCODE_VASMED_REQUEST_20261028.txt. Keep published muscle chapter protected.

## SADb/SNS narrative checkpoint (2026-10-28)
Current local dissertation 304 pages, zero errors/undefined references. Read Notes/committee_revision_20261027/SADB_SNS_NARRATIVE_20261028.md (under Dissertation) for the current pass. Lead SADb with 1,393 literature records; 943 is the app's Papers category, not the full collection or a deduplicated count across model/review categories. The SNS chapter restores the MATLAB W2L attempt -> knowledge gap -> tools/curriculum -> functional demonstrations narrative, with detailed diagnostics in Appendix D. Curriculum graphic now active in Figures/60-sns. Ben directed agents to stop changing biomimetic results; do not resume such edits without a new specific request. Torque/published sources and torque graphics unchanged in this pass. No commits/pushes or Overleaf upload.

## Live publication upload (2026-10-28)
Ben authorized upload to both existing Overleaf projects. Revised dissertation 307 local / 309 live; paper 32 + supplement 10. Zero live errors or undefined references. Updated W2L feedback and perturbation comparisons; Di Russo failed adaptation documented; duplicate harness caveats removed. Protected chapter 20 and biomimetic results frozen. See Notes/committee_revision_20261027/OVERLEAF_UPLOAD_20261028.md.

## Reflex figure correction (2026-10-28)
Figures 6.5 and 6.6 corrected against the two Simulink builders: all six feedback connections shown and 6.6 panel labels aligned. Results unchanged. Current dissertation 307 local / 308 live; zero errors. See committee revision REFLEX_FIGURE_ACCURACY_20261028.md.

## Pipeline publication update (2026-10-28)
Former Figure 6.2 is now Figure 7.4; Chapter 6 has an implemented-tools workflow with SOLIDWORKS, SNS-Simulink editor, Simscape, and MuJoCo. Current dissertation 308 local / 309 live, zero errors. Vastus directive: move origin ONLY; insertion follows OpenSim function. See PIPELINE_REVISION_20261028.md in committee revision notes.

## Individual reverse-pulley example waived (2026-10-28)
Ben elected to forgo the individual example. Do not resume it as a publication dependency. Both manuscripts now transition to the Bolen (2019) whole-leg comparison table; table values unchanged. See WHOLELEG_TRANSITION_20261028.md. Current local dissertation 307 pages; paper 32 + 10 supplement; both live builds zero errors/undefined references.

## SNS table update (2026-10-28)
Table 6.1 restored from the earlier seven-item contribution list; former curriculum Figure 6.4 becomes Table 6.2. Knee and arm figures now 6.4/6.5. Current dissertation 307 local / 308 live, zero errors or undefined references. See SNS_TABLES_20261028.md.

## Latest flow and layer-verification pass (2026-10-28)
Latest completed pass: FLOW_AND_VALIDATION_20261028.md. RG/PF/MN two-cycle tests and Gait2392 IK/contact overlay integrated; seven edited chapters read back from Overleaf and matched locally. Local dissertation 314 pages; live 315, Errors 0 / Warnings 0. Root delivery PDF/ZIP updated. Published muscle chapter, torque chapter, Appendix C, and paper Main.tex unchanged during this pass. Li and native Di Russo locomotion replication remain incomplete; reduced Rybak verification passed all 13 checks. No commits/pushes.


## Knee transient and Session 1 robot integration (2026-10-28)

Latest completed update: KNEE_AND_ROBOT_UPDATE_20261028.md. Verified transient knee response replaces startup panel A; Session 1 CAD robot still and matched comparison integrated, with MN-clamp and foot-mount assumptions explicit. Local 319 pages; live 320, Errors 0 / Warnings 0. Edited sources read back and matched. Root delivery PDF/ZIP updated. Protected muscle/torque sources and paper unchanged. No commits/pushes.


## Appendix C drawings, dimensions, and pulley schematic (2026-10-28)

Latest Appendix C pass: APPENDIX_C_CORRECTIONS_20261028.md. Registered bone drawings, G travel/force distinction, biomimetic evaluator tables, optimizer/physical bounds, Training/Validation wording, and shared reverse-pulley schematic integrated. Final-test table explicitly lists model inputs; actual per-actuator measurements and the noted model/prose metadata differences remain unconfirmed. Local dissertation 321 pages/live 322 (0 errors/0 warnings); paper 33 + supplement 10, no errors or undefined references, existing paper font warnings. Results and coefficients unchanged. No commits/pushes.


## Measured test dimensions and human-target comparison (2026-10-28)

Latest measured-dimensions/target clarification: MEASURED_DIMENSIONS_AND_TARGET_20261028.md. Table C7 now records individual resting/tendon lengths: flexors 561/28 and 560/30 mm; extensors 828/92 and 826/85 mm. Shared prediction inputs remain separate. Both manuscripts explicitly state that the -86.5-degree measurement exceeds the human target; the 2.06 N m shortfall is against the pressure-specific prediction only. All nine extensor measurements retain their meet/exceed conclusion. No data, coefficients, fit values, or curves changed. Local dissertation 321 pages/live 322; paper 33 + supplement 10. No commits/pushes.


## Consolidation completed (2026-10-28)
Dissertation 311 pages local/live; paper 33 plus 10 supplement. Consolidated methods, SADb, SNS, Discussion, Conclusion, and appendices; adopted flexor row 77 is the dated two-bracket/two-transform result. Published Chapter 20 and biomimetic results preserved. Twenty-nine verified comments resolved; seven remain, including all extensor threads. Tracked changes remain pending. See Notes/committee_revision_20261027/CONSOLIDATION_COMPLETED_20261028.md. Delivery PDFs/ZIPs refreshed; no commits/pushes.

## Hunt citation correction for future revision (2026-10-30)
Ben identifies Hunt's four-part method as a professional-meeting lecture: A. J. Hunt, *Real-time control of dynamic walking in a dog-like robot*, February 15, 2019, 2nd Intel Neuromorphic Research Community (INRC2) Meeting. Minimal slide credit: "A. J. Hunt, INRC2 Meeting, Intel Labs (Feb 15, 2019)." Apply in the next deck revision and a separate dissertation session; exact citation and scope are in `Documentation/Reports and Papers/Dissertation/Notes/committee_revision_20261027/HUNT_INRC2_CITATION_NOTE_20261030.txt`. This note does not authorize unrelated manuscript changes.

## Generated defense files stay local (2026-10-30)
Keep generated PowerPoints, PDFs, review bundles, and companion exports under each defense revision's ignored `output/` folder; scratch copies, renders, and derived media stay in ignored `build/` and `assets/` folders. Do not commit generated defense artifacts. Preserve authoring sources and original reference decks/templates. Ben is assigning the broader repository-size/history cleanup to ZCode; the specific PowerPoint retention rule below authorizes superseded deck-file deletion, not broader asset deletion or history rewriting.

## Defense master and retention (2026-10-30)
Ben selected Rose green: deep `#174D24`, leaf accent `#58D51B`, white body-slide backgrounds, and original plot colors. Preserve original C3NS honeycomb and small original logo/footer (38 pt / 16 pt). Current pointer: `Documentation/Reports and Papers/Dissertation/Defense/current_deck.json`. Keep only newest TWO final generated main-defense PPTX revisions, now 16 and 17; original reference presentations/templates and separate AH001 talk exempt. Revision 17 has 70 main slides (33 min 51 sec planned) and 53 hidden question slides. All 123 rendered/inspected; zero native text-overflow flags. AJH's 17 narrative/figure comments addressed; see v17 output/AJH_Review_Response_v17.txt and build/comment_compliance.json. Actuator/mechanics expanded to slides 12-48; neural tools condensed to 49-64. SADb last at 117-123. Supplied native treadmill/free-drop videos embedded on 52; newer Root-fixed GIF on question 74. All 155 original media/chart/workbook/master/layout/theme resources unchanged. Outputs/build assets are Git-ignored. Recorded clips predate the later W2L geometry/support correction and must not be described as corrected-model evidence. New flexor test photograph still pending. Separate dissertation Hunt citation revision remains deferred.

## Native W2L recording and comparison checkpoint (2026-10-30)
Original AnimatLab folders are unchanged. The tested copy is `Neuromechanical_Models/W2L_Treadmill_FrozenRoot`; its frozen Root and translating slab support native recording (~0.928 m belt travel over ten seconds). Matched legacy/96-neuron bilateral-RG trials are in `W2L_Comparison_20261030/README.txt`: 104 successful native runs, MN/joint traces, screenshots, and Deng pulse-protocol transfers. Air contacts verified zero after moving the hidden default Ground below the test area. Both free models fall, including with constant 50% upward force and no balance constraint. These are new separate trials, not changes to established dissertation results or full rat-model replications. Generated results and recording copies are Git-ignored.

## Final publication checkpoint (2026-10-30; supersedes historical page counts)
Current local/live dissertation 297 pages, paper 32 plus supplement 11. LIVE: dissertation Errors 0/Warnings 1; paper Errors 0/Warnings 19; supplement Errors 0/Warnings 11. See Documentation/Reports and Papers/Dissertation/Notes/second_pdf_comments_20261030/FINAL_DIRECTIVE_COMPLIANCE.md for C1–C19, source anchors, final framing, and verification. Chapter 7's current Overview→four aims with individual Future Work→closing segue was explicitly kept by Ben after clarification. Dissertation 33 tracked changes accepted/41 comments resolved/3 pushbacks retained; paper 127 individually assessed changes accepted/17 comments resolved/9 pushbacks retained. Acceptance did not change reviewed source text; final uploaded dissertation sources and 7 bibliography additions match. Twelve coordinate metadata cells were corrected from saved MAT fields; no fit/evaluator/model/optimizer run. No database/Zotero writes, commits, or pushes. Protected muscle chapter and recorded results remain frozen; other unmarked audit proposals are not approved by this pass.

## Targeted figure/layout pass and live-paper review freeze (2026-10-30)
Current local dissertation is 298 pages; paper snapshot 32 plus supplement 11. Dissertation live Errors 0/Warnings 1. Ben explicitly approved Chapter 6 section 6.4, Methods and Verification of Software Tools: seven paired tool cases in Table 6.1 order, followed by Discussion 6.5. Chapter 7 stays approved; Conclusion has three SADb sentences and a separate SNS paragraph. Figures 4.11/4.14 and SADb Tabs/G callouts are corrected through reproducible generators. Superseded versions are in the respective Deprecated folders; Archive evidence and data remain intact. Current records: Notes/figure_polish_20261030. The pending-only audit v2 is seven pages; the original 83-page audit is preserved.

Ben's colleague is now reviewing the live paper. No further paper uploads or broad replacements; present remaining proposals in PAPER_TARGETED_CHANGE_QUEUE.md for Ben to choose. Continue approved targeted local ProofFinal/Figures work, then reconcile against the colleague's current live edits before applying any selected paper change. Paper Main.tex was unchanged in this pass; two requested figure files were updated before the freeze. No refits, simulations, optimization, commits, or pushes.


## W2L geometry and passive support copies (2026-10-31)
New recording experiments are isolated in `Neuromechanical_Models/W2L_Geometry_20261031`, `W2L_Geometry_Newer_20261031`, `W2L_VirtualWalker_20261031`, and `W2L_VirtualWalker_Newer_20261031`; read their README.txt and ANATOMICAL_LIMITS.md before reuse. Corrected rotated center-to-hinge placement and shifted pose-relative limits preserve original anatomical RoM. Pose: L hip extension 10°/knee flexion 10°, R hip flexion 20°/knee flexion 55°. Geometry copies keep Root frozen; passive-support copies unfreeze Root and add low-mass lateral hip wings over invisible x rails (22 mm wing clearance versus 10 mm stance-toe clearance). Both final support copies pass 10.1 s native tests with MN/joint/RootY recordings; they drift backward with the treadmill and do not establish forward or unsupported walking. Neural/muscle payloads and existing source/recording projects remain unchanged. GUI opening was not tested. Deck v17 clips predate this geometry correction.
