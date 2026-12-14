# KompareXXVII | Eight 20 mm redesigns

**[Two-axis torque plots with OpenSim gait ranges](PathAudit/GaitBoxes/Right_side_torque_and_gait.pdf)** · [Home knee coordinates, foot attachments, and torque target definitions](PathAudit/GaitBoxes/SUMMARY.md).

**[Verified CrossPoints and the saved tibial insertion](PathAudit/FRAME_CHECK.md)** · [Eight paths](PathAudit/eight_paths_verified.png) · [AARL knee, cam, lumbar, and bilateral clearances](Recheck/SUMMARY.md) · [Packaging proposal for all 27 groups](Recheck/PACKAGING_PROPOSAL.md). The results below preserve the original four-for-one actuator survey. Its torque coverage does not establish installation clearance.

**[Two-axis lumbar check, signed moment arms, and independent actuator counts](PathAudit/SUMMARY.md)**. The original lumbar row below covers extension alone. The medial gastrocnemius row measures the ankle and takes plantarflexion as positive. Its signed optimized ankle moment arm is −29.51 mm in the OpenSim coordinate convention.

All eight designs increased the mean moment arm in the target direction. 7 met or exceeded the human torque target at every sampled pose. All eight retained tension and repeated exactly in a fresh MATLAB process.

The 16 former 40 mm actuators became 64 parallel 20 mm actuators. Including the 19 unchanged sites gives 117 actuators for the 27-site right-side inventory. The historical baseline has 51. The four-for-one rule sets the count. Each 20 mm unit uses its own length-dependent force at 620 kPa.

| Muscle | Parallel 20 mm | Travel ratio | Rest / tendon (mm) | Mean geometric arm, start → optimized (mm) | Fixed points met | Optimized met | Worst deficit (N·m) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Erector Spinae | 4 | 1:1 | 114.88 / 9.68 | 41.25 → 50.27 | 0/31 | 31/31 | 0.000 |
| Semimembranosus | 8 | 2:1 | 811.75 / 20.00 | 8.66 → 26.22 | 6/25 | 25/25 | 0.000 |
| Vastus Intermedius | 4 | 2:1 | 569.27 / 30.73 | -6.53 → 54.58 | 0/5 | 4/5 | 0.353 |
| Soleus | 8 | 2:1 | 266.96 / 22.36 | 44.87 → 54.14 | 10/25 | 25/25 | 0.000 |
| Medial Gastrocnemius | 12 | 2:1 | 384.32 / 41.57 | -8.36 → 29.51 | 0/25 | 25/25 | 0.000 |
| Tibialis Posterior | 4 | 3:1 | 326.63 / 25.00 | 17.98 → 33.43 | 0/25 | 25/25 | 0.000 |
| Gluteus Maximus | 12 | 2:1 | 606.13 / 38.94 | 49.33 → 53.19 | 6/15 | 15/15 | 0.000 |
| Adductor Magnus | 12 | 3:1 | 453.63 / 45.90 | 13.78 → 48.87 | 4/15 | 15/15 | 0.000 |

## Where torque falls short

- vas_int_r at -120.00° knee produced 27.575 N·m against 27.928 N·m.

## How to read the comparison

The fixed-point control uses the final count, transmission, resting BPA length, and tendon length with the starting coordinates. This isolates the effect of moving points. The arm comparison uses rigid geometry before bracket deflection. At each sample the sign of the target torque sets the positive direction. A negative value means the line pulls the other way. The reported means use trapezoidal weights normalized over the allowed domain. Loaded arms and signed torque are reported separately. A pass requires tension and signed torque meeting the local target within 0.000001 N·m at every sampled pose.

Erector spinae starts at the stock Gait2392 pelvis and torso attachments. The 2019 path has two upper turns and crosses the joint once. The initial 2:1 travel setting is a search guess. Direct, 2:1, and 3:1 transmissions were evaluated. The 31-angle lumbar extension test spans −20° to 15° and uses four independent lines with compliant mounts and the functional routing solver's local constraints. The old two-axis 2019 sweep has different geometry and loads.

The seven other sites use their original torque grids and masks, with one shared tendon per parallel group in the survey model. The two hip sites each have 15 allowed samples. Vastus intermedius has five distinct knee angles with the other axis fixed. Its two guides follow the femur, as in bipedal_kinematics_bi_hip.m. The tibial insertion and its rigid copy stay together. Torque uses the line of tension crossing the joint. Distal guides on the same body cancel the internal cable forces between them. This changes five routes relative to the historical end-only calculation. The final checks use solved BPA contraction between 0 and 24%.

The search varied the travel ratio, resting BPA length and tendon length, and point positions. It first tested 25 mm displacement per leg point, then up to 50 mm on deficient routes and 85 mm for the knee. The lumbar points used the OpenSim-based surface patches and standoff bounds. The objective rewarded signed target coverage and larger leverage, with penalties for slack, constraint violations, and torque deficits. Final knee and lumbar adjustments minimized the number of misses and worst deficit while requiring at least 0.1 mm of mean leverage improvement. A final small adjustment was retained only if it met every torque target without losing tension.

**Scope.** These are computational sizing candidates. A passing sample grid does not establish continuous coverage, installable 4-, 8-, or 12-unit bundles, structural capacity, interference clearance among sites, or gait performance. No common CAD layout was solved. The MuJoCo sizing adapter retains its own body paths.

## Files and reproduction

- [Per-site values and verified MATLAB paths](summary.csv), [each sampled pose](sampled_torques.csv), and [every starting and optimized coordinate](point_changes.csv).
- [Configuration inventory](../route_configurations.csv), [point inventory](../route_points.csv), [configuration PDF](../table412_configurations_review.pdf), and [historical inputs](../Sources/Table412). The inventory's fmax_N column belongs to the historical reference muscle. F620_per_BPA_N in summary.csv is the actuator force scale.
- [Solver](fit20.m), [first pass](search20.m), and [progress](CHECKPOINT.md). Each phase saves a history and a best candidate. Only the verified MATLAB files listed in summary.csv supply the current tables. In the target histories a violation value of 1000 marks an early rejection before the full constraint check.
- In this directory run the following stages with MATLAB R2025a. Completed searches are cached. Use a clean output directory containing the scripts and inputs.csv under KompareXXVII to reproduce from scratch. Replay must start in a separate process. Then run publish20.py and rebuild the standalone table in the parent directory.

~~~powershell
matlab -batch "run20('search')"
matlab -batch "run20('refine')"
matlab -batch "run20('routing')"
matlab -batch "run20('target')"
matlab -batch "run20('polish')"
matlab -batch "run20('trim')"
matlab -batch "run20('replay')"
& D:\Anaconda\envs\myo\python.exe publish20.py
~~~
