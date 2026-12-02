# ZCode computational run manifest — 2026-11-22, easteregg2

Session root: `D:\temp\zcode_dissertation_review\session_20261122\`
Environment: `D:\Anaconda\envs\myo\python.exe` (simulations), `D:\Anaconda\python.exe` (PyMuPDF 1.28.2 text/analysis).
Repo: `D:\GitHub\Bipedal_Robot` @ `1693896d` (clean; `Final/` identical to `477ae532`).

## Version intake (all hashes SHA-256)

| Version | File | SHA-256 | Pages | Relation |
| --- | --- | --- | --- | --- |
| Live Overleaf export | `C:\Users\Ben Bolen\Dissertation_Handoff\Live_Overleaf\Bolen_Dissertation.pdf` | `aa51a1d7c060b8f4286797fde36c68d2c0e04fe8703c6a047b876d8516994ce6` | 353 | reviewed version; matches `live_snapshot.json` |
| Live source ZIP | same folder, `Bolen_Dissertation.zip` | `b7fdeb12d6fa07dfc6c4ee5b84cd98d5ced090874d5d85ae871788a1d693337e` | 170 entries | content-identical to repo `Final/` (CRLF-only), except `02-abstract.tex` lacks one trailing newline |
| Finalized working reference | `D:\temp\dissertation_final_build\Dissertation_Handoff\Bolen_Dissertation_Review.pdf` | `deaba99867b93382f8f9f4c4c11ecf5b584cbd0b8c7b5f4c3083a6197f9735e2` | 353 | manifest-verified (13/13 file hashes match) |
| ETD candidate (rebuilt) | `C:\Users\Ben Bolen\Dissertation_Handoff\ETD_Candidate\ETD_Candidate_Rebuilt.pdf` | `2a16b8ca9b6edef387c7c427f46f5913dfa2b02c9e70f094ba4d6dfb78dd6d7a` | 353 | matches its provenance file |

Page-level normalized-text comparison (PyMuPDF): **live vs review-reference: 0 of 353 pages differ** — the hash difference is compilation metadata (Overleaf vs local build), not content. **Live vs ETD candidate: 17 pages differ** = abstract (p3), acknowledgments (p5), one TOC entry (p9, §6.4 page number 149→152), and the pre-revision Chapter 6 region (pp156-165, 167, 169, 172-173). ETD candidate is genuinely older text; submission identity remains unverified (per its provenance file).

## Sim 1 — compliant rank-6 recruitment fit + 1.1 cm fore-aft

- Input chain verified: `D:\temp\dissertation_fsa_revision\anatomical\bsolve_out.npz` sha `f0adfe56c2e1339f…` matches `quasistatic/recruitment.json` `native_sha256`; compliant static step documented there (max fiber equilibrium error 1.9e-10 N; rms activation change 0.0351).
- Fresh-process rerun: `fsa_backsolve.py --input D:\temp\dissertation_human_curriculum\quasistatic\bsolve_out.npz --output …\replay5_compliant_fsa` → **bit-identical** to `quasistatic/fsa_results/fsa_backsolve.json`: dynamic centered VAF R `0.8476843617952263` (printed 84.8 %), L `0.843140881925832` (printed 84.3 %); per-side minimum rank 6/6; every fitted `pf_to_mn_dynamic_g_uS` identical to 0.0e+00.
- Native record of record (repo `spinal/fsa_results/fsa_backsolve.json`): rank r5/l6, dyn VAF 0.8626/0.8350 — confirmed separate, untouched.
- Fore-aft check: `replay2_robotbody/stage5_selected.npz` `kinematics[:,0]` (pelvis-subtree CoM x): first −0.091154 m → last −0.080628 m = **+1.05 cm net over the full 16 s trial** (printed "about 1.1 cm", §6.5.4 p.175 / §D.1.5 p.305 — verified). Trial-range excursion is 9.30 cm; the printed sentence says "displacement over the full trial" = net, which is the correct reading.

## Sim 2 — multiobjective human-model calibration (pareto_reference)

- Independent recomputation from `trials.json.gz` (852 trials): physical_50_N = 531 evaluations, 428 eligible, **0 combined target hits** (angle < 17.7779202° AND both stances in 58–64 %); 27 within ±3 pp, 13 within ±2 pp; exactly 3 angle-improvers (recruitment trials 16, 38, 63). Matches README §Measured outcomes.
- Old-score analysis (what `historical_stored_50` rewarded): mean stance R/L = 73.1/65.6 % (historical, n=233) vs 69.5/61.6 % (physical, n=428); share of trials with both stances inside 58–64 %: 19.7 % historical vs 6.3 % physical. The old channel-sum threshold corresponded to ~25 N physical force, so it counted sub-50 N contact as stance, inflating stance fractions and making the 61 % target look easier. Study-mix confound noted for the angle comparison.
- Fresh-process finalist replays (`verify_pareto_feedback.py --jobs 3 --extended-holdout`): all **9/9 schedule cells reproduce the README table exactly** (minimum_angle 16.98/21.12/21.53°; best_angle_at_three_pp 18.48/20.89/21.20°; balanced 18.16/21.78/21.07°, with matching stance pairs). Perturbation block of the stance-constrained selection: **8/8 kept ≥6 loading cycles, 1/8 both stance targets, 0/8 stance+angle** — exactly the documented claims.
- Outputs: `replay6_pareto/{minimum_angle,best_angle_at_three_pp,balanced}/` (+ per-controller logs).
- Tradeoff statement (combined target missed): the front trades angle error against stance error — the best angle (16.98°) runs R-stance 80.8 %; holding both stances within ±3 pp costs ≥1.5° angle (18.48°); the 22/28 s schedules degrade angle to 20.9–21.5° for every selection, and the 16 s stance agreement does not persist in longer trials.

## Sim 3 — robotbody curriculum remaining conditions

- All eight source hashes + atlas hash re-verified against `study.json` frozen record before running (MATCH).
- Nine fresh replays (2 designs × stages 1–4 + baseline stage 5; selected stage 5 carried forward from the verified prior run), each `--dt .0005 --rank 0` with `--fit refined` (1/2/5) or `--fit local` (3/4): outputs + installation records in `replay7_robotbody_stages/`.
- Outcomes: 8/9 complete full duration; `baseline_s3_local` exited at 4.1 s ("sleeve extension outside force domain", `ext_hal_l` short by 2.36 mm at 170.7 kPa) — consistent with the README's stage-3 baseline search record (4 nominal passes of 58), no printed claim contradicted.
- Condition ladder confirmed: suspension ≈1.00 BW lift with zero foot load (stages 1–2), 0.35 lift standing (stage 3), 0.73–0.785 lift ground (stage 4), 0.261 reduced lift (baseline stage 5). Neurons 252→264 as feedback stages add cells; 54 routes commanded in every trial; chamber pressures ≤620 kPa ceiling; per-run mean foot loads, assistance RMS, knee excursions, loaded-knee ranges extracted to the summary table in the report.
- Neither design passes all five stages in these single-config replays — matches the README's stated conclusion.
- **Held-out knee-offset verification (added):** `--pose-offset ±1.25` on the selected stage-5 config (tags `stage5_selected_pose1.25` / `stage5_selected_poseM125`): both complete, contact accepted, support 0.5047 BW, onsets **5 right / 6 left** — matching the documented "nominal and perturbed starts recorded five right and six left loading onsets" and the dissertation's "those counts held when the initial posture… changed". (Halved-timestep condition verified in the prior session; the 10 ms contact-constant variant of the separate 79 %-lift ground table remains carried, not rerun.)

## Sim 4 — tables, W2L claims, timing

- **Table 4.12 / C14**: isolated rerun of `area_coverage_20261031.py` (trapezoidal angular-domain quadrature; copy at `replay8_table412/`) reproduces the frozen record **bit-identically**: baseline 37.3527/92.9977 %, selected 65.8091/99.3056 % (printed 37.35/93.00/65.81/99.31); all 27 C14 rows equal to the record at printed precision (ties use round-half-even). Input mats hash-verified against `canonical_replay.csv` + manifest. The older point-count aggregates (37.28/65.19/92.44/98.81) remain history-only, as the KompareXXVII REPORT states.
- **Table 6.4**: rows 3–4 record-anchored — `NeuroAcceleration_20261104` wall times 92.944098/91.516304 s and kernel 0.895287/0.555062 s match the printed 92.944/91.516 and 0.895287/0.555062 exactly. Rows 1–2 (199.624/29.284 s complete; 179.079/9.780 s neural; 1,025-cell BiW2Lvar+): the benchmark bundle and its saved record were **not found** on easteregg2 (searched `spinal/` trees, `D:\temp\dissertation_*`, `NeuroCampaign*`/`NeuroAcceleration*`, git history of `60-sns.tex` — introduced at `c897b2c3` with no artifact pointer). Not re-timed: an unmatched benchmark could not be compared to the printed values. Recommendation: archive the producing bundle next to `pareto_reference` or have Ben identify the session that ran it.
- **W2L phase/progression**: see text report §findings (artifact hunt delegated; internal-consistency finding recorded).

## Reproduced-vs-new ledger

Carried forward from the 2026-11-21 report (not rerun): Table D2 force replay, four-muscle harness + retune replays, robotbody stage-5 nominal/0.25 ms, CAD ideal-actuator trial, FSA conductance example, knee/arm reflex MATLAB trials. New this session: everything above. Not run (reported as gaps): Table 6.4 rows 1–2 re-timing; W2L 30 s deletion/push replays pending artifact location.
