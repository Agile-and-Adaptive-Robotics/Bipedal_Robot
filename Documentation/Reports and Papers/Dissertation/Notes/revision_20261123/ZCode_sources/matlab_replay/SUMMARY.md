# MATLAB replay of Chapter 4 design-of-record values (recovered 2026-11-25)

Replay by evaluation only: no optimizer was run and nothing was refit. Scripts and logs are in this folder (`mr_00_smoke.m` to `mr_03_routes.m`, `logs\`). The first run of `mr_03_routes.m` was cut off by a usage-limit interruption after a printing error at line 164; that line is fixed and the script was relaunched (`logs\mr_03_routes_rerun.log`).

## Tables 4.6, 4.7, 4.8, 4.9, C11, C12 (`logs\mr_02_pinned.log`)

**107 of 114 printed values reproduce at their printed precision.** Every value with the design factors enabled matches to within 2e-4 relative.

Headline reductions of Section 4.3.2, replayed from the test data:

| Quantity | Printed | Replayed |
|---|---|---|
| Flexor training mean RMSE | 81 % | 81.24 % (8.6559 to 1.6241 N m) |
| Flexor validation mean RMSE | 80 % | 80.37 % (7.5876 to 1.4896 N m) |
| Extensor training mean RMSE, three tests | 60 % | 60.07 % (2.4976 to 0.9972 N m) |
| Extensor validation mean RMSE, three tests | 57 % | 57.02 % (2.5541 to 1.0977 N m) |
| Biomimetic extensor FVU | 85 % | 85.11 % |

The seven values that differ, all by less than 0.1 %:

- Flexor training mean, maximum residual, factors enabled: printed 3.617, replayed 3.6165 (a rounding edge).
- Biomimetic flexor baselines (factors disabled) for the 10 mm and 20 mm actuators: RMSE, FVU, and maximum residual. For the 20 mm case the printed values (14.8064, 3.3672, 23.7218) equal the rigid torque stored in the data file, while the evaluator replay gives 14.8028, 3.3656, 23.7147, a uniform offset of 0.004 N m (`logs\mr_02b_flxbase.log`).

## Cam-extensor route, Table 4.11 (`logs\mr_03_routes.log`)

| Quantity | Printed | Replayed |
|---|---|---|
| Minimum surplus over the required envelope | +30.83 % | +30.8294 % at 0.808° |
| Minimum margin above the human reference | +39.77 % | +39.7737 % at −22.8° |
| Moment-arm range | 59.4 to 102.8 mm | 59.3992 to 102.7503 mm |
| Mean moment arm | 72.4 mm | 72.3595 mm |

The saved-context replay and a fresh build of the context agree to 0.000e+00 N m.

## Direct routes, Table 4.10 (`logs\mr_03_routes_rerun.log`, finished 2026-11-25, exit 0)

| Route | Quantity | Printed | Replayed |
|---|---|---|---|
| Flexor, two 20 mm BPAs, 620 kPa | Predicted torque | −81.23 to −3.864 N m | −81.2343 to −3.8643 N m |
| | Human reference | −23.16 to −2.461 N m | −23.1587 to −2.4612 N m |
| | Minimum margin | 5.01 % at −106.9° | +5.0069 % at −106.87° |
| Extensor, two 20 mm BPAs, 620 kPa | Predicted torque | 35.45 to 109.4 N m | 35.4525 to 109.3595 N m |
| | Human reference | 20.25 to 50.32 N m | 20.2478 to 50.3214 N m |
| | Minimum margin | 5.02 % at −20.2° | +5.0249 % at −20.20° |

Saved-context and fresh-context replays agree to 0 N m (flexor) and 1.4e-13 N m (extensor). The extensor objective at the saved design equals the stored best (0.109099837).

## Cam route, Table 4.11 (same log)

| Quantity | Printed | Replayed |
|---|---|---|
| Minimum surplus over the required envelope | +30.83 % | +30.8294 % at 0.81° |
| Minimum margin above the human reference | +39.77 % | +39.7737 % at −22.8° |
| Pressure | 269 to 507 kPa | 268.54 to 507.24 kPa |
| Bend radius | 96.9 mm | see note below |
| Clearance at 10° | 43.1 mm | 43.1259 mm |
| Moment arm | 59.4 to 102.8 mm, mean 72.4 mm | 59.3992 to 102.7503 mm, mean 72.3595 mm |

All 21 checked values match at printed precision. The log shows 19 of 21 because two checks were passed fractions instead of percent.

One labeling point for Ben: the replayed 269 to 507 kPa is the pressure that reaches the plain human target. Reaching the required envelope (1.05 times human) takes 275 to 518 kPa. Table 4.11 labels the row "Pressure to meet required envelope".

Not evaluated by this replay: the 96.9 mm bend radius was not among the checked values.

## Section 4.2.4 shortfall intervals (`fig411_intervals.json`, scripts `fig411_intervals.py` and `sec424_which_reference.py`)

Read from the vector paths of Figure 4.11(B) itself (`Figures/30-torque/FlxGrp.pdf`), not from a model re-evaluation. Axis calibration comes from the printed tick labels, so angles are good to about a degree and ratios to a few percent.

| Reference | Predicted torque below the reference | Below 80 % of the reference |
|---|---|---|
| Short head of biceps femoris (the plotted curve) | 61° to 108° of flexion | never (lowest ratio 0.83 near 90°) |
| Long head | never | never |
| Both heads | 4° to 112° | 19° to 108° |
| Printed in Section 4.2.4 | 60° to 100° | 78° to 103° ("within a ±20 % band about the human mean") |

- The first printed interval is close: the curve is below the reference from about 61°, and it returns above at about 107°, not 100°.
- The second printed interval is not supported by the figure or by `OpenSim_Bifem_Results.txt`. Against the plotted reference the shortfall never reaches 20 %.
- The figure shows one reference curve, labelled "Human model (max)". No mean or band is drawn.
- Proposed wording for Ben: "fell below the magnitude of the human reference between about 61° and 107° of knee flexion, by at most 17 % near 90°". The band and the 78° to 103° interval need a source from Ben or should come out.
- A model-based evaluation in MATLAB would give the final numbers.
