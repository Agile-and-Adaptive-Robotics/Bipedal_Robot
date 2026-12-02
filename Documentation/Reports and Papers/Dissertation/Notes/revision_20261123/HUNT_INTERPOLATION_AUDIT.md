# Hunt interpolation and baseline audit

The printed Hunt and shared-domain Improved BPA rows reproduce exactly to their displayed precision. Their relatively low RMSE is primarily a consequence of scoring the common domain where the Hunt prediction is finite. A genuine pressure-grid mismatch exists in the legacy lookup generator, but correcting that grid alone changes these RMSEs by at most 0.022 N·m. It does not explain a dramatically better fit. No manuscript, figure, source dataset, or saved result array was changed by this audit.

All repository paths below are relative to `D:\Github\Bipedal_Robot`. New audit computations ran locally on EB475WS4 in MATLAB R2025a Update 1. The only mechanics call was `minimizeFlxPin(0,Inf,Inf,1:5)`, with six parallel workers, taking 40.27 seconds. No optimization or locomotion simulation ran.

## Reproduced table rows

Fresh results, in the manuscript's panel order:

| Resting length / trial | Hunt/common RMSE | Improved BPA/common RMSE | Common samples / measured samples | Common measured-angle range | Table 4.6 baseline RMSE |
|---|---:|---:|---:|---|---:|
| 48.5 cm / 1 | 5.779209 | 4.870608 | 75 / 90 | −71° to −8° | 7.617391 |
| 41.0 cm / 5 | 6.633412 | 6.073645 | 15 / 22 | −105.3° to −74.8° | 9.694361 |
| 45.7 cm / 2 | 5.314949 | 4.465180 | 17 / 20 | −86.5° to −33.9° | 8.802626 |
| 40.6 cm with tendon / 4 | 3.945390 | 3.225584 | 14 / 19 | −113.5° to −50.769° | 6.372528 |

RMSE units are N·m. This reproduces the Hunt rows 5.779/6.633/5.315/3.945 and Improved BPA rows 4.871/6.074/4.465/3.226. The source is `tmp/paper_bridge/figscripts/gen_FlexorCampaign.m:64–106`, not a fit performed against these knee measurements. The lookup contains force in N; pressure queries are in kPa. Relative contraction is dimensionless, knee interpolation uses degrees on both grids, and the negative sign denotes flexion.

The generator evaluates the saved 30 × 19 force table using two-dimensional cubic spline interpolation, converts force to knee torque, sets over-contracted force to zero, and sets negative contraction to NaN. It then uses linear `griddedInterpolant` interpolation onto experimental angles and scores both Hunt and Improved BPA on `isfinite(Mh_at)`. The retained masks contain no angular extrapolations. Independent SciPy cubic-spline and linear-angle interpolation reproduces the retained MATLAB torque values within 8 × 10⁻¹⁵ N·m and all four RMSEs within 2 × 10⁻¹⁵ N·m. No angle ordering, degree/radian, pressure-unit, or force-sign error was found. Comparing the planar torque construction with the full cross product changes torque by less than 5 × 10⁻⁵ N·m.

The second table scores the evaluator's available prediction domain, containing 90, 21, 20, and 17 finite predictions in this order. Do not describe this as a comparison on identical sample sets. Also, Table 4.5 uses the saved rigid prediction `bpa.M`, whereas Table 4.6 uses the freshly evaluated `bpa.M_p`. Their common-domain values agree to floating-point precision for the plain actuators; the tendon case differs slightly because its evaluator retains cable compliance (common RMSE 3.220960 rather than 3.225584). The saved class and evaluator also use different stretch cutoffs: −0.02 versus −0.03 (`MonoPamDataExplicit.m:308`; `minimizeFlxPin.m:575`). Table 4.5's local `gof3` uses unadjusted SSE/SST for FVU, while Table 4.6 uses the adjusted `Go_OfF.m:47–51` convention. These distinctions should be named if the tables are explained together; the original identification reductions are unchanged.

## Verified interpolation defect and bounded alternatives

`Code/Matlab/Functions/LookupTable_generate.m:1–10` defines 19 pressures using `linspace(0,620,19)`. The legacy knee generator instead assigns the same 19 columns to `linspace(0,620,20)(2:20)` (`gen_FlexorCampaign.m:74`). Its first column is therefore labeled 32.6316 kPa instead of 0 kPa. Only the final 620 kPa column is unchanged. The 40.6 cm trial's 623.43 kPa query additionally uses slight spline extrapolation beyond the table ceiling.

All alternatives below retain the same common masks and unadjusted RMSE definition:

| Resting length | Published lookup replay | Correct pressure grid only | Direct current HuntEq, fixed εmax = 0.171 | Direct current HuntEq, each actuator's εmax |
|---|---:|---:|---:|---:|
| 48.5 cm | 5.779209 | 5.800798 | 5.222735 | 5.924016 |
| 41.0 cm | 6.633412 | 6.638808 | 6.249378 | 6.782972 |
| 45.7 cm | 5.314949 | 5.323245 | 6.048022 | 5.631099 |
| 40.6 cm with tendon | 3.945390 | 3.941773 | 3.955783 | 3.714727 |

The two direct columns are diagnostics, not interchangeable corrections. The saved lookup uses a 0.171 basis and is queried using each actuator's normalized contraction. That operation is not algebraically identical to inserting the actuator's maximum contraction into the implicit Hunt equation, whose denominator includes a force-dependent contraction term. Moreover, regenerating the table from the current `HuntEq.m` reproduces its finite/NaN pattern but differs from the saved values by up to 4.172476 N. The exact earlier coefficient/rounding provenance of `ForceStrainForFit.mat` remains unverified. Direct positive-force solutions satisfy the current equation to less than 2.3 × 10⁻¹³ kPa and remain on the principal tangent branch.

**Disposition:** retain the verified common-domain explanation. Correct the pressure coordinates in any newly approved legacy-lookup rebuild. Before replacing the printed Hunt comparator, choose and name the force-model basis, preserve its original coefficient record, and regenerate its figure and corresponding table together. Do not silently substitute either direct column or alter the adopted design factors and training/validation reductions. The existing October 26 audit and direct-generator headers anticipated these differences, but their surviving `Hunt_series_audit_20261026.csv` is header-only; the calculations above are a fresh verification, not reliance on that header.

## W2L108 and CAD identity check

W2L108 is a MuJoCo adaptation of the native Li–Deng-derived walker with a moving treadmill and retained mechanical rails/guides. The source record is `Code/MuJoCo_SNS/spinal/virtual_walker_20261031/README.md`, especially its native-circuit/MuJoCo-port description and source-body import paragraph. `Documentation/Reports and Papers/Dissertation/Defense/Session1_Handoff_20261104/experiments_20261104/LiDeng_W2L108_RESULT.md` identifies the 108-cell/216-edge trial, 8/7 clear swings, +0.908 m belt-relative travel, and retained support. “A later controller” alone is an inadequate label for that model/experiment; name the MuJoCo adaptation and moving treadmill. This check did not alter its controller.

The AARL SOLIDWORKS assembly and its joint/attachment geometry are introduced before the overview table in `Documentation/Reports and Papers/Dissertation/Final/chapters/60-sns.tex:38`; detailed CAD-model methods follow at §6.3. The table's “CAD robot” can explicitly identify that assembly-derived model. It should not imply that its geometry first appears only at the later control-results paragraph.

## Audit artifacts and input identity

Fresh scripts, logs, JSON results, and array exports are under `D:\temp\dissertation_revision_20261122`: `hunt_interpolation_audit.m`, `hunt_interpolation_audit.log`, `hunt_interpolation_audit_results.json`, `hunt_interpolation_audit_arrays.mat`, `hunt_equation_crosscheck.m`, `hunt_equation_crosscheck.log`, `hunt_equation_crosscheck_results.json`, and `hunt_equation_crosscheck_arrays.mat`.

| Input | SHA-256 |
|---|---|
| `Code/Matlab/Functions/ForceStrainForFit.mat` | `2e4107eb8f26c858471cdd15ce51f30d844519e8f9408a4fa19eb567a442c729` |
| `Code/Matlab/Functions/HuntEq.m` | `1befd56bb188390ba61db45cf142f94a6b567deaa7d3194b8851b53454ab93a3` |
| `Code/Matlab/Functions/LookupTable_generate.m` | `f420adbeb4221f1538a8901a9ce4a52eae26dbdaf0ebecebc21724499a3e7eb6` |
| `tmp/paper_bridge/figscripts/gen_FlexorCampaign.m` | `25a0ab49a29d004152c1a32364ef68fa3c65457eb1e25a19adb9289b4673f44f` |
