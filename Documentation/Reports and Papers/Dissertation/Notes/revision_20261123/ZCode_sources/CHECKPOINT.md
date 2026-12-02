# CHECKPOINT — ZCode dissertation review session (easteregg2)

Updated 2026-11-25. If the session is cut off by a usage limit, resume from this file.
Rule in force: every result goes to disk as soon as it exists; update this file after each step.

## Where things are

- Session root: `D:\temp\zcode_dissertation_review\session_20261122\`
- `scripts\` all drivers; `live_text.txt` page-marked live PDF text; `live_src_20261122\` extracted live source
- Reports: `FINAL_REPORT_20261122.md`, `ZCODE_INDEPENDENT_FINDINGS.md`, `RUN_MANIFEST.md`, `BIBLIOGRAPHY_FINDINGS_20261124.md`
- Memory: `C:\Users\Ben Bolen\.zcode\cli\memories\projects\bipedal_robot-af70b948e480be95\memory\`
- Repo `D:\GitHub\Bipedal_Robot` @ `1693896d`, branch `KneeTestSetup_BenBo_stw`; sims use `D:\Anaconda\envs\myo\python.exe`; PDF/LaTeX tools use `D:\Anaconda\python.exe`; MATLAB `D:\Program Files\MATLAB\R2025a\bin\matlab.exe -batch`

## Rules in force (Ben)

- Say "validation", never "hold-out"; say "perturbation trials", never "basin"; call simulated bodies "models".
- Figures must build from MATLAB scripts; do not spend a lot of time on figures.
- No commits or pushes. Ben commits through GitHub Desktop. `thesis.bib` only through byte-safe Python.
- Record each long run's output file before launching; use `PYTHONHASHSEED=0` for replays.

## Done and verified

1. Versions: live export `aa51a1d7…` equals the finalized reference in text (0 of 353 pages differ); ETD candidate is older text on 17 pages. Details in `FINAL_REPORT_20261122.md`.
2. Compliant rank-6 fit 84.8 %/84.3 % reproduces bit-exactly (`replay5_compliant_fsa\`). Fore-aft displacement +1.05 cm.
3. Human-model calibration: 531 runs recounted, 0 combined hits; all 9 finalist cells and the perturbation claims reproduce (`replay6_pareto\`).
4. Robotbody curriculum: all stages replayed (`replay7_robotbody_stages\`, `replay10_robotbody_checks\`). 79 % lift = finalist index 1: 7/7 onsets in all four conditions. 78.5 % lift: nominal passes; exactly 4 of 8 gain perturbations pass (rng 7131). 50.5 % lift stiffer contact 5/5. MATLAB surface residual 0.002 N.
5. Table 4.12 and C14 reproduce bit-identically (trapezoidal quadrature, `replay8_table412\`).
6. W2L: all 26 saved 30 s trials reproduce bit-identically; perturbed ones need `PYTHONHASHSEED=0` (`replay9_w2l\`, `replay9_w2l_hash0\`).
7. Figures 4.13 and 4.14 rebuilt without the gold prediction markers by `Notes\figure_names_and_overview_20261119\validation_figures\draw_validation_figures.m`. Prose sentence removed at `30-torque.tex:744`. Dissertation builds with 0 errors, 352 pages (control from committed source = 353 pages with the one-line orphan on printed p. 122).
8. T1 font-encoding test build: 0 errors, 352 pages, text extraction fixed (`build_t1\`).
9. Bibliography: 25 of 147 DOI-bearing entries differ from publisher records (`BIBLIOGRAPHY_FINDINGS_20261124.md`, records in `bibcheck\`).
10. ChatGPT-review verification (`verify2\`): 34 of 153 contents links land 1 to 3 pages early; Figure 2.4 is Fig. 6 of the ASME paper; flexor pressures confirmed.

## Uncommitted working tree (for Ben to commit)

- `Figures/30-torque/extensor_validation.pdf` and `.alt.txt`
- `Figures/30-torque/flexor_validation.pdf` and `.alt.txt`
- `Final/chapters/30-torque.tex` (one sentence removed)
- `Notes/figure_names_and_overview_20261119/validation_figures/draw_validation_figures.m` (new)
- Stale and not yet updated: `validation_figures/verify.py`, `verification.json`, `VALIDATION_FIGURES.md` describe the old four-series figures.

## In progress

### A. Spiking versus nonspiking (Ben's priority) — RESULTS IN `spiking_v4\SUMMARY.md`

Ben: results "seem to be garbage… need to match better or I maybe just cut". Proposed bar: rhythm period within 10 % on the neural-only driven test, tuned only there; then suspended model and ground trial.

Recovered 2026-11-25 from the files the cut-off run had written:

- October mirror reproduces the dissertation: period 0.62107 s against 0.39922 s (55.57 %). Each 20 s run costs 252 s of wall time.
- November mechanism on its own anchor (standing controller): matches. Periods 2.130 and 2.149 s against 2.132 s; bilateral phase error 0; within-leg phase error 0.006 cycle; motor-neuron voltage RMSE 6.06e-05 mV (standing) and 0.0228 mV (deafferented); fresh-process repeat exact. The tool's old burst counter miscounts ripple peaks; the reviewed detector passes.
- November mechanism on the dissertation's walking controllers: cannot be built. `virtual_walker_20261031/gait_central_spiking.py` asserts exactly 16 populations named `RG_` or `PF_S`; the 410-cell reference controller and the suspended configuration have 4. New model code would be needed.

Status: STOPPED at the stated stop condition. Ben has three options (see `spiking_v4\SUMMARY.md`): (1) present the comparison where it holds and keep the October numbers only as the reason that mirror was retired; (2) generalize the wrapper and re-run the three comparisons; (3) tune the October mirror. Recommended: 1.

### B. MATLAB replay of Chapter 4 tables — COMPLETE, RESULTS IN `matlab_replay\SUMMARY.md`

- `logs\mr_02_pinned.log`: 107 of 114 printed values reproduce. Section 4.3.2 reductions replay to 81.24 / 80.37 / 60.07 / 57.02 / 85.11 %.
- `logs\mr_03_routes_rerun.log` (finished, exit 0): Tables 4.10 and 4.11 reproduce; the log's two "DIFF" lines are a unit slip in the check. Labeling point: the 269 to 507 kPa row is the pressure to reach the plain human target; the required envelope takes 275 to 518 kPa.
- Section 4.2.4: from the Figure 4.11(B) vector paths the predicted torque is below the plotted reference from 61° to 108° of flexion and never below 80 % of it. The printed 78° to 103° interval has no support in the figure or the reference file.

## Open decisions for Ben

- Spiking section: accept the 10 % target; accept replacing the October mirror with the November mechanism (central cells keep their ionic currents).
- Bibliography: apply the unambiguous corrections; decide the six mixed entries.
- Prose: extensor paragraph (`30-torque.tex:742`) and the Chapter 8 sentence still discuss the removed prediction markers.
- Add `\usepackage[T1]{fontenc}`; fix contents-link anchors in the class; Figure 2.4 credit to the ASME paper.
- W2L knee placement: a 2026-10-31 note corrected an 11.5 mm knee-anchor error in AnimatLab copies only; whether the MuJoCo W2L model shares it is unchecked.
- Table 6.4 rows 1 and 2: benchmark bundle not found, so not re-timed.
