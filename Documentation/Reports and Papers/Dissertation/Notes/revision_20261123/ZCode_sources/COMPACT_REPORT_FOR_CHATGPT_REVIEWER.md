# ZCode computational report — dissertation verification, 2026-11-22 (easteregg2)

Compact report for the EB475WS4 review handoff. Full independent text findings are recorded separately on easteregg2 and are NOT included here, per the independent-review protocol (compare after both reviews exist). Machine: easteregg2, `D:\Anaconda\envs\myo\python.exe`, repo `D:\GitHub\Bipedal_Robot` @ `1693896d` (clean).

## Version intake (hashes establish the lineage)

| Version | SHA-256 (first 16) | Pages | Result |
| --- | --- | --- | --- |
| Live export `Bolen_Dissertation.pdf` | `aa51a1d7c060b8f4` | 353 | matches `live_snapshot.json`; carries the finalized abstract + acknowledgments |
| Finalized working reference `Bolen_Dissertation_Review.pdf` | `deaba99867b93382` | 353 | manifest 13/13 file hashes match repo `Final/` at `477ae532` = HEAD |
| ETD candidate rebuilt | `2a16b8ca9b6edef3` | 353 | matches its provenance file; submission identity unverified |

**Page-level text comparison: live vs finalized reference — 0 of 353 pages differ.** The hash difference is compilation metadata (Overleaf vs local build), not content. Live ZIP vs release ZIP differ only in the two author files (both now final). **Live vs ETD candidate — 17 pages differ**: abstract (p3), acknowledgments (p5), one TOC page number (p9), and the pre-revision Chapter 6 region (pp156–165, 167, 169, 172–173). The ETD candidate is genuinely older text.

## Simulation and check outcomes

1. **Rank-6 compliant-recruitment fit (§D.1.4, 84.8 %/84.3 %)**: saved record now exists at `D:\temp\dissertation_human_curriculum\quasistatic` (input chain hash-verified to `dissertation_fsa_revision\anatomical\bsolve_out.npz`). Fresh-process rerun of `fsa_backsolve.py` reproduces the record **bit-identically** (dynamic centered VAF R 0.8476843617952263, L 0.843140881925832; rank 6/6; all fitted conductances equal to 0.0e+00). The repo's native-muscle record (0.8626/0.8350, rank r5/l6) is separate and untouched.
2. **1.1 cm fore-aft (§6.5.4/§D.1.5)**: measured from `replay2_robotbody/stage5_selected.npz` kinematics CoM-x channel: first −0.091154 m → last −0.080628 m = **+1.05 cm net over the full trial** ("about 1.1 cm" verified; the sentence's "displacement over the full trial" reads as net displacement, which matches).
3. **Human-model multiobjective calibration (`pareto_reference`)**: independently recomputed from `trials.json.gz` — 531 physical evaluations, 428 eligible, **0 combined target hits** (<17.78° AND 58–64 % stance both legs); 27 within ±3 pp; 13 within ±2 pp; 3 angle-improvers. Fresh-process replay of all three selected finalists over 16/22/28 s reproduces **all 9 documented cells exactly**; the stance-selection's perturbation claims (8/8 ≥6 cycles; 1/8 stance targets; 0/8 combined) reproduce exactly. Old-score analysis: the historical channel-sum threshold (~25 N physical) inflated stance fractions ~3–4 pp on average and nearly tripled the within-band rate vs the physical 50 N convention.
4. **Robotbody pressure curriculum**: all 8 source hashes + atlas re-verified against `study.json` before running. Nine fresh stage replays (both designs × stages 1–4 + baseline stage 5; selected stage 5 carried forward) — 8/9 complete full duration; baseline standing (local fit) exits at 4.1 s outside the sleeve-extension domain (`ext_hal_l` −2.36 mm at 170.7 kPa), consistent with the documented stage-3 baseline record. Support ladder 1.00 BW (suspension) → 0.35 (standing) → 0.73–0.785 (ground) → 0.261 (reduced lift); 54 routes commanded; pressures ≤620 kPa.
5. **Table 4.12 / C14**: isolated rerun of the trapezoidal angular-domain quadrature reproduces the frozen record **bit-identically** — baseline 37.3527/92.9977 %, selected 65.8091/99.3056 % (printed 37.35/93.00/65.81/99.31); all 27 per-site rows match at printed precision. (The older point-count aggregates 37.28/65.19/92.44/98.81 are retained history, per the KompareXXVII report.)
6. **Table 6.4**: rows 3–4 are record-anchored (`D:\Users\Ben Bolen\NeuroAcceleration_20261104`: wall 92.944098/91.516304 s; kernel 0.895287/0.555062 s — both match print). Rows 1–2 (199.624/29.284 s; 179.079/9.780 s; 1,025-cell BiW2Lvar+): **the benchmark bundle and its saved record were not found on easteregg2** after a thorough search — not re-timed because an unmatched workload cannot be compared to the printed values. Recommend Ben archive that bundle or identify the producing session.
7. **W2L §D.4.2/§D.4.3 internal consistency** (flagged for both reviews to check): D.4.2 reports 28 L/21 R primary strikes, phase 0.496, 2.246 m; D.4.3's "intact condition" reports 34 L/22 R, phase 0.498, 2.239 m, with a 40 N push "including in the intact condition" and 25 % upward force named only in D.4.3. The text does not state whether these are different trials or different counting rules; the 7 mm displacement difference says not a pure recount. Artifact hunt continuing; editorial resolution is a one-sentence fix once the relation is known.

Carried forward unchanged from the 2026-11-21 ZCode replays (verified then, not rerun): Table D2 muscle-force replay, four-muscle harness + retune replays, robotbody stage-5 nominal + 0.25 ms, CAD ideal-actuator trial, FSA conductance example, knee/arm reflex MATLAB trials.

## Run artifacts

All new runs, logs, and scripts: `D:\temp\zcode_dissertation_review\session_20261122\` — `replay5_compliant_fsa\`, `replay6_pareto\{minimum_angle,best_angle_at_three_pp,balanced}\`, `replay7_robotbody_stages\` (9 runs + installations), `replay8_table412\`, `scripts\`, `RUN_MANIFEST.md` (this content in full), `live_src_20261122\` (extracted live source), `live_text.txt` (page-marked live text). No manuscript, reference-data, or repo-source files were modified. No commits, pushes, or Overleaf actions.

ZCode — 2026-11-22.
