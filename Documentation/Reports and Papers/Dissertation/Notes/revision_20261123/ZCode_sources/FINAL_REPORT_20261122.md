# ZCode independent review — live dissertation + computational verification, 2026-11-22 (easteregg2)

> **Terminology correction (Ben, 2026-11-22):** the phrase "hold-out" is retired. Where this report says "holdout"/"held-out" for the knee-fit test splits, read "validation". Where it says "held-out knee-offset" for the robot curriculum, read "perturbed starting posture". The dissertation itself still uses "held out of each fit" and "holdout validation" in three phrases (`30-torque.tex` lines 344 and 657); changing those is Ben's call. The knee-fit training/validation splits are not in question (Ben's ruling on the other review's Decision 1: three training and three validation tests were used; the later re-run of the evaluator file does not change the results of record).

Reviewer: ZCode. Machine: easteregg2, repo `D:\GitHub\Bipedal_Robot` @ `1693896d` (clean). Version of record: the 353-page live Overleaf export (`aa51a1d7…`). My independent findings were saved to `ZCODE_INDEPENDENT_FINDINGS.md` BEFORE any comparison with the other machine's review, per protocol. Nothing in the manuscript, reference data, or repo sources was modified; no commits, pushes, or Overleaf actions. Run manifest: `RUN_MANIFEST.md`. Compact report + manifest already delivered to the EB475WS4 handoff for the ChatGPT reviewer.

## 1. Version verdict

- **Live export ≡ finalized working reference in rendered text: 0 of 353 pages differ** (page-level normalized comparison). The SHA-256 difference (`aa51a1d7` vs `deaba998`) is compilation metadata only. Repo `Final/` matches the review manifest at `477ae532` = HEAD; the live ZIP source is content-identical to it (one trailing-newline byte in `02-abstract.tex`).
- **ETD candidate is genuinely older text**: 17 pages differ — abstract, acknowledgments, one TOC page number, and the pre-revision Chapter 6 (§§6.1–6.4.3 region). Its ProQuest identity remains unverified; only a Ben-supplied upload or `_ETD_Submission` export can settle that.
- The finalized abstract and acknowledgments are present in live, reference, and repo; wording preserved. One consequential item for Ben's awareness (no edit made): acknowledgments p. iii, "assistance in proofreading giving insight from experience…" garden-paths without a comma or "and".

## 2. Overall verdict

The live dissertation is internally consistent, cleanly bounded in its locomotor claims, and — on the computational side — every central number I could trace reproduced, several bit-exactly. The text findings below are minor: cross-reference and naming gaps, not results or claims. Prioritized list follows; each is Ben's decision, with the smallest defensible repair named.

## 3. Prioritized findings (merged from four readers + my own; provenance marked)

**High**

1. **§4.2.4 shortfall intervals mutually inconsistent as stated** (printed 109; `30-torque.tex:618`): "did not exceed… maximum human isometric flexion torque between 60° and 100°… within a ±20 % band about the human mean it still fell short… between 78° and 103°." If max ≥ mean pointwise from one reference, the band interval must lie inside [60°, 100°]; 103° > 100° is impossible unless the two references differ, which is unstated. Repair: recheck against the Figure 4.11(B) data; fix the bound or name the two references. [ME reader F1]
2. **Tables 4.5 and 4.6 share the column label "Improved BPA" with different values for the same tests** (printed 102 vs 104; `30-torque.tex:496-513` vs `:527-551`; e.g., 48.5 cm RMSE 4.871 vs 7.617). The text never reconciles why Figure 4.7's "unoptimized" prediction is much closer to measurement than the Table 4.6 baseline the headline 81 % reduction is measured against. Repair: one sentence stating what differs (evaluator kinematics version or inputs), or rename Table 4.5's column. [ME reader F2]
3. **§4.3.4 measured-torque reduction has no measurement-side documentation** (printed 116; `30-torque.tex:740`): the load-cell attachment point relative to the knee center, the LC angle convention, and the wrench-transform equations appear nowhere, so the central validation numbers (29.02–51.17 N·m; margins 0.24–3.52 and 0.42–17.0 N·m) cannot be recomputed from the dissertation. The prediction side is fully documented; the measurement side is not. Repair: a short Appendix C subsection "Final-test torque reduction" (fixture geometry, LC convention per the 2026-10-04 ruling, transform), cross-referenced here. [ME reader F3; consistent with the repo's standing "update the d/ang reaction-point constants" caveat]
4. **Ch1 ownership gap — "Our first neuromechanical model… we tuned its controller by hand"** (printed 4; `10-introduction.tex:16`; same lens at :10). The advisor corrected exactly this pattern in Ch6 on Nov 19 (NOV19-C-6aff4f28…, −2; tracked edits NOV19-T2/T3 "our"→"my"); Ch6 was patched, Ch1 was not. Repair: one clause ("My first neuromechanical model, built with Connor Morrow for a course project [Bolen and Morrow, 2020], …"). [advisor reader F1; I verified the sentence and the advisor evidence]
5. **W2L108 used twice in the main text before its only definition** (printed 157 `60-sns.tex:232` and 160 :274; definition only in App D, printed 288). Violates the standing first-use rule (BEN-NOV18-FIRST-USE tracks W2L108). Repair: gloss at first use reusing App D's wording. [advisor reader F2; verified by grep]
6. **§D.4.2 vs §D.4.3 intact baselines differ without the text saying why — RESOLVED to a support-level difference** (printed 309/311; `95-AppendixD.tex:381/393`). Artifacts verified this session: D.4.2's 28 L/21 R, phase 0.496, 2.246 m = `reports_20261027_codex/verified_20261027_112820.json` at harness knob `wsup=0.7` (measured mean 18.586 %); D.4.3's 34 L/22 R, 0.498, 2.239 m = `perturbation_results.json` `panel_control` at `wsup=0.25` (18.319 %). Same fitted gains, different runs; D.4.3 names "25 % of body weight," D.4.2 never states its level. Repair: name D.4.2's harness setting or add one clause in D.4.3. [my finding, artifact-resolved; neuromechanics reader independently flagged the mismatch]

**Medium**

7. **Eq. (4.25) is not the wrapping loss that was identified** (printed 86; `30-torque.tex:285-292` vs `94-AppendixC.tex:238`): the pinned extensor used two normalized arcs (R1 = 12 mm over 27° to −23°, R2 = 40 mm, with arc-length normalizers) and the redesign uses the arc sum b(θk) of Eq. (C11); the adopted χ3 = 0.158 belongs to that implementation. Repair: display the implemented expression once in C.4 and mark Eq. (4.25) as the generic per-arc form. [ME reader F4]
8. **Eqs. (4.35)/(4.36) omit the weights Tables 4.2–4.4 assign** (printed 95; `30-torque.tex:397-405`): Joff, Jrest, Jstrain, Jcontr, Jwrap, Janchor print with unit coefficients while carrying 10³–10⁷ weights, so Jflx/Jext as printed are not the objectives minimized. Repair: inline all weights or reference the tables for them. [ME reader F5]
9. **Extensor tendon 36.8 mm (C.6) vs 92.49 mm (C.1), same 827.7 mm resting length** (printed 251 vs 244). Repo check resolves it: the cam design of record carries 92.49 mm (`save_cam_result_20261014.m:37`); 36.8 mm is the superseded direct route, which C.6 never labels. Repair: tag each number with its route. [ME reader F6, repo-resolved]
10. **F_BPA symbol collision** — dimensionless normalized surface factor in Eq. (4.23) vs force in newtons in §4.3.5 (printed 85 vs 119). Repair: star the normalized factor. [ME reader F7]
11. **Abstract claims "virtual-harness-assisted balance," but the balance evidence is fixed-base** (`02-abstract.tex`; `60-sns.tex:228`). Repair: "postural recovery, and harness-assisted stepping behaviors." Ben's finalized wording — flagged, not edited. [advisor reader F4; verified]
12. **"Self-supported waddle" while rails carry weight** (printed 160; D.3.4 title printed 301). Repair: "a waddle with more self-carried weight." [advisor reader F5]
13. **Ch8 conclusion names no concrete future experiment** (printed 185; `80-conclusion.tex:14`); Ben's Nov-18 reader directive binds Ch6's conclusion but not yet the dissertation-level one. Repair: one sentence (e.g., the §7.2.2 torque–velocity power test). [advisor reader F7]
14. **W2L census 95 vs 96 neurons unreconciled** (printed 282 vs 234; `95-AppendixD.tex:144`, `93-AppendixB.tex:205`). [neuromechanics reader #2]
15. **BiW2Lvar+ lineage: 1,025 vs 1,033 cells unbridged; D.3.1 states no size** (printed 164, 291–293, 320) — same gap that leaves Table 6.4 rows 1–2 unanchored. Repair: clauses in D.3.1 and D.6. [neuromechanics reader #7; matches my Table 6.4 investigation]
16. **79 % vs 78.5 % lift in consecutive D.1.5 paragraphs** (printed 280–281). [neuromechanics reader #4]
17. **D.4 intro's 1.72 m W2L trial has no census/harness/cross-ref** (printed 307; `95-AppendixD.tex:372`) — it is the w2l_wean record (drive weaned to 0.60). [neuromechanics reader #6]
18. **Two evaluator filenames for the adopted flexor fit; reporting evaluator (minimizeFlxPin.m) differs from the fitting evaluator (2trans mode)** (printed 246–250; `94-AppendixC.tex:194/:313`). Repair: name the generator and state whether the re-evaluation reproduces the 2trans predictions. [ME reader F9]
19. **"Maximum usable contraction of 0.255" has no in-document source** (printed 113; `30-torque.tex:677`; Fig. 3.3(b) covers 10 mm only). [ME reader F12]
20. **Table B4 connection-count spread (7,430 vs 1,186/7,908/7,762) unexplained** — the conditional-topology rule (cells built only when gain > 0) is stated nowhere though D.4.3's 35-zeroed-parameter deletion depends on it. [neuromechanics reader #9]

**Low**

21. Ack grammar stumble (p. iii, "proofreading giving insight"). [mine]
22. "Suspended" residual in App B (printed 228/230) — the one air-trial word not saying what carried weight. [neuromechanics reader #5]
23. Figure D3 duplicate caption without "Continued." (printed 295–296; house pattern at `70-overall.tex:44`). [neuromechanics reader #1; carried from 11-21 review]
24. Self-referencing "Section 4.1.4" (printed 77; `30-torque.tex:95/:253`). [mine + ME reader F10]
25. syn6 census (794 cells) missing from the variant ledger. [neuromechanics reader #8]
26. Pathway-link counts 119 vs 118 vs "same count" (Ch5 vs Table E3 caption). [neuromechanics reader #10]
27. Broken cross-reference C.6→"Table C2" for release angles (they are prose in C.1). [ME reader F8]
28. Dangling l620 in the hybrid-method paragraph (printed 76; `30-torque.tex:89`). [ME reader F11]
29. C.8 "force gain 1" reference ambiguity. [ME reader F13]
30. C.5 "initial flexor population in Table C10" wording. [ME reader F14]
31. Table C10 "χ0 = 10x0" typography. [ME reader F15]
32. Duplicated equipment paragraph §4.1.2 vs §3.1.2; C.1 double intro. [ME reader F16]
33. 21 mm text vs 11.0 mm effective (Table C5) biomimetic flexor tendon — mapping unstated. [ME reader F17]
34. "Future researchers can…" anaphora in §7.2.4. [advisor reader F10]
35. "I wanted" narration in Ch1 close (printed 4). [advisor reader F8]
36. Claim-strength consistency "met or exceeded" vs "exceeded" (Ch4/7 vs Ch8/abstract). [advisor reader F6]
37. Abstract "actuator (BPA)" singular/plural. [advisor reader F9]
38. Severin 1967 bib entry opens lowercase; archived ZIP `thesis.bib` lags the live bib. [neuromechanics reader #11]

**Protected Chapter 3 (no edits proposed; for Ben's erratum list)**

39. Prose RMSE 0.004537/10.6 % matches neither Table 3.2 column (Model 0.005118/10.3 %; Validation 0.0245/10.6 %). [ME reader + prior review + mine]
40. §3.3.1 asymptotes 470/1460 N vs Eq. limits 476.7/1449.1 N — within-10 %-of-Festo conclusions unaffected either way. [ME reader + mine]
41. §3.3.2 l0 = 54 mm, 300 kPa example: Eq. chain evaluates to ≈106 N (~3 % error), not the stated 112 N (8 %) — the stated error is conservative; 54 mm is also below the tested 112–518 mm range without an extrapolation note. [ME reader]
42. Table 3.1 likely transposed column pair: Eq. (3.5) at 620 kPa is numerically Eq. (3.7), yet the "Our Model" statistics differ, and Eq. (3.5)'s Festo block coincides with Eq. (3.7)'s model block to three digits. [ME reader]
43. Eq. (3.5) hard-codes the 10 mm offset 0.0075 m while quoting 20 mm coefficients (offset 0.013 m); figure axis labels use φ vs ⌀ in prose. [ME reader]

## 4. ME-reader verification work (Ch3/Ch4/Appendix C)

Beyond the findings merged above, the ME reader recomputed and confirmed from the repo: every mean in Tables 4.6/4.7 exactly; §4.3.2's 81/80/60/57/85 % reductions; Table 4.9 against the code ledger `[3.937370e-3, 3.997873e4, 1.473375e4]` (`Plot_KneeFlxBio_all.m:34`) and the Table C10 bounds; holdout splits consistent across §4.1.4/C.1/C.5; Tables 4.8/4.11 against the cam record (incl. C.8's 31.30→30.83 / 42.34→39.77 adjustment); Table 4.12 means recomputed from Table C14 with "improved at 23, unchanged at 4"; the tackle relations energy-consistent with G = n rightly distinguished from wheel count; Eqs. (4.1)–(4.2) constructions correct; the +5.3° encoder correction present in code; C.7's 1.31° grid and release-angle offsets check out; provenance line-cites spot-checked; no banned "plant," no bare units, knee-flexion-negative respected.

## 5. Computational outcomes (summary; details + commands in RUN_MANIFEST.md)

1. Compliant rank-6 fit 84.8 %/84.3 %: record exists; fresh rerun **bit-exact**. Prior blocking finding closed.
2. 1.1 cm fore-aft: measured **+1.05 cm** net over the full trial. Closed.
3. Pareto calibration: counts recomputed (531/428/**0** target hits); **9/9** finalist schedule cells + **8/8-1/8-0/8** perturbation claims reproduce; old convention inflated stance ~3–4 pp.
4. Robotbody curriculum: 9 stage replays (+2 held-out knee-offset runs) with hash-verified sources; baseline standing exits the sleeve domain at 4.1 s — consistent with the record.
5. Table 4.12/C14: trapezoid quadrature rerun **bit-identical** (37.35/93.00/65.81/99.31 + all 27 rows).
6. Table 6.4: rows 3–4 anchored to the NeuroAcceleration record; rows 1–2 bundle **not on disk** — unresolved provenance, recommend Ben archive the benchmark.
7. W2L D.4.2/D.4.3: every printed metric anchored on disk (four md5-identical replays, 12/12 basin, deletion panel, input maxima); the D.4.2/D.4.3 count difference resolved as wsup 0.7 vs 0.25.

## 6. Coverage log

Personally read end-to-end: title/copyright/abstract/dedication/acknowledgments (pp i–iii), TOC and lists (PDF 6–20), Chapter 1 (1–10), Chapter 2 (11–41, incl. §2.10), Chapter 3 (42–67), Chapter 4 (68–122), Chapter 5 (123–135), Chapter 6 (136–167), Chapter 7 (168–183), Chapter 8 (184–185), references (186–207, form-level + spot checks), Appendix A (208–222, opener + §A.1.2 + §A.4–A.5 skim), Appendix B (223–248, opener + §B.4 calibration + §B.5 connectome skim), Appendix C (249–267+300–308, §C.4–C.5 + Table C14 full), Appendix D (268–328: D.1, D.2 opener+D.2.1–D.2.2, D.3.4–D.3.6, D.4.1–D.4.4, D.6 in full; D.2.3–D.3.3 skim), Appendix E (329–333). Delegated deep reads: advisor-calibrated (Ch1/Ch6 opening/Ch7/Ch8/abstract), ME (Ch3/Ch4/AppC), neuromechanics (Ch2/Ch5/Ch6§6.3–6.7/AppB/AppD/AppE) — all three reported; findings merged above with provenance. `review.py --check-results-openings` on live sources: 0 flags, 0 stale, 0 reopened; the 12 recurring-question families are all covered by the combined findings.

## 7. Examples worth preserving

1. `60-sns.tex:4` — the Ben-approved gap sentence ("slow simulations and manual tuning made a systematic search impractical").
2. §2.10's footage framing ("documentary context, not gait evidence") and the Webb-standard validation chain — precise, honest, and correctly bounded.
3. §D.4.1 clearance loss/recovery and the bridge-encoder diagnosis (printed 276, "reaches its upper limit as soon as L ≥ Lmax − L0") — checks that name the correction and the measured disagreement.
4. `70-overall.tex:6` — "A knee can meet the first requirement and still fail the second."
5. App C's provenance style (files, rows, line numbers) — my Table 4.12/C14 re-derivation closed to bit-identity against it.

## 8. Open items for Ben

- Table 6.4 rows 1–2 benchmark bundle: archive it or identify the producing session.
- The 22 findings above: all are Ben's call; proposed repairs are minimal and none change numbers.
- The archived ZIP `thesis.bib` lags the live bib (rebuild risk only).
- ProQuest identity of the ETD candidate remains unverified without a Ben-supplied upload.
