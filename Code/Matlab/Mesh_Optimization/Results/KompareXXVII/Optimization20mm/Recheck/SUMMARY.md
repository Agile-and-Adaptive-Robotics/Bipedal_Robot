# AARL knee registration, 20 mm actuators, and available space

**[Home landmarks, foot-frame checks, and torque plots with gait ranges](../PathAudit/GaitBoxes/SUMMARY.md)** · [PDF](../PathAudit/GaitBoxes/Right_side_torque_and_gait.pdf). The upper posterior femoral pivot is 21.85 mm anterior to the Gait2392 tibial origin. The −0.93 mm coordinate difference below refers to the CAD shank origin. Use the pivot for the comparison with Steele’s upper posterior femoral point.

**[Cam check with the original tibial insertion](../PathAudit/FRAME_CHECK.md)**. The earlier seven-BPA trial below moved the insertion by 29.93 mm. With the saved insertion restored, a 538.815 mm tendon met 121/121 torque targets. The 566.373 mm tendon met 38/121 at that same insertion. The [comparison](../PathAudit/frame_and_tendon.png) shows both curves.

**No complete installation passed.** All three leg routes met the signed isometric torque targets before packaging. The right-side space check accommodated 26 of the 30 BPAs at full inflation, leaving four calf BPAs unplaced. Mirroring those positions at neutral produced 15 overlapping pairs. The lumbar design passed its loaded calculation but depended on a large initial length deficit.

[Packaging proposal for all 27 groups](PACKAGING_PROPOSAL.md) · [Run log](CHECKPOINT.md) · [Reproduction and file guide](REPRODUCE.md) · [Delivery checks](verification.log)

## 1. What changed at the knee

I aligned the right hip frames with x anterior, y superior, and z right. The reference is the stock Gait2392 model. The robot is the AARL Y7 AH001 assembly identified by the saved model hash in [registration.json](registration.json). This was a kinematic evaluation in MuJoCo 2.3.7 with the model step fixed at 2 ms. The shank pin and the instantaneous center of rotation describe different things.

| At 0° knee angle, relative to the hip | Gait2392 (mm) | AARL (mm) | AARL minus Gait2392 (mm) |
|---|---:|---:|---:|
| Tibial frame origin or shank pin, x | −4.50 | −5.43 | −0.93 |
| y | −395.82 | −478.88 | −83.06 |
| z | 0.00 | 25.76 | 25.76 |
| Instantaneous center, x | −8.46 | 24.18 | 32.64 |
| Instantaneous center, y | −401.47 | −461.91 | −60.44 |

The frame origins are 86.97 mm apart. At home, the instantaneous center is 32.64 mm farther anterior and 60.44 mm farther inferior on the robot. I computed the center from the derivative of the shank translation with knee angle in radians. I solved the robot knee linkage at 241 angles from −120° to 0° in 0.5° increments. The largest loop residual was 1.96 × 10⁻¹² m. [Knee stations through motion](station_sweep.csv)

An attachment belongs to its host body. The cam has a separate MATLAB tibial datum. Its in-plane correction to the robot pin at home was +0.88 mm in x and −36.07 mm in y. The planar cam model then used the moving robot transform. The hamstring attachments followed the hip, thigh, and shank frames. The calf optimization seeded its femoral guide from the instantaneous-center change and used the robot ankle and the Gait2392 heel offset (−48.77, −41.95, 7.92) mm. Ankle motion here is a sagittal hinge approximation with the OpenSim coordinate sign. The [actual transforms and path equations](legPaths.m) specify the assumptions.

## 2. Static capacity before packaging

Each row uses a 20 mm nominal BPA at 620 kPa. The travel ratio is cable travel divided by actuator shortening under the ideal tackle convention. For example, 3:1 triples travel and divides the available tension by three before transmission losses. The number of sheaves still depends on the physical reeving.

| Right-side target | Parallel BPAs | Travel ratio | Rest / tendon per line (mm) | Active and meeting all target axes | Minimum signed surplus (N·m) | Fresh process |
|---|---:|---:|---:|---:|---|---|
| [Vastus intermedius, cam](cam_G3.csv) | 7 | 3:1 | 257.65 / 566.37 | 121/121 | Knee +4.09 | Exact |
| [Semimembranosus and semitendinosus together](semi_G2.csv) | 12 | 2:1 | 329.20 / 626.25 | 169/169 | Hip +2.70, knee +0.79 | Exact |
| [Medial gastrocnemius](calf_G3.csv) | 11 | 3:1 | 175.88 / 254.25 | 169/169 | Knee +2.66, ankle +0.93 | Exact |

The knee range was −120° to 0°. The cam used 1° spacing. Each biarticular group used a 13 × 13 grid crossing that knee range with hip flexion from −15° to 110° or ankle angle from −50° to 20°. The reference torque equals maximum isometric force times the active force–length multiplier times the signed OpenSim moment arm. The reference estimates fiber length by subtracting slack tendon length from the routed length. The cam interpolates 61 individual vastus intermedius targets to 121 angles. The earlier survey used a different target and knee construction. For example, at −120° its vastus target was 27.93 N·m and the individual-muscle target here is 15.54 N·m. The change in surplus cannot be attributed to the cam alone. [Target generator](../../../../Functional_Routing_20261027/campaign_20261103/fr_remainingTargets.py) · [Previous survey](../sampled_torques.csv)

The optimizer tested **465 candidates per route**, split among travel ratios 1, 2, and 3. It moved four planar coordinates for the cam and eight for each biarticular route. Two additional scalars controlled the fraction of each bay occupied by the resting BPA and tendon allowance. This gives six continuous variables for the cam and ten for each biarticular route. Each evaluation compared integer counts 1 through 12 using copies of the same independently reeved line. The objective penalized slack, infeasible contraction, torque deficits, and extra actuators. Coverage required positive finite tension, 0–24% contraction, and torque in the reference direction meeting the magnitude on every relevant axis. Signed surplus is robot torque times the target sign minus the target magnitude.

| Same geometry with one fewer BPA | Poses meeting every target |
|---|---:|
| 6 vastus intermedius | 92/121 |
| 11 hamstring | 151/169 |
| 10 medial gastrocnemius | 163/169 |

These counts are specific to the found routes. They do not establish a global minimum. The leg force calculation uses one compliant line along an equivalent changing path, then multiplies its torque by count. A shifted BPA needs its own end fittings, cable guides, and new equilibrium solve. The force results do **not** validate the shifted locations below. [All nine ratio finalists](leg_comparison.csv) · [Search and scoring](leg20.m)

### Where the guides and cam contacts are

The [earlier straight route](../PathAudit/signs_guides.png) shows a fixed femoral guide and the tibial insertion joined by a straight cable. The higher guide is outside that crop. In the plotted layout, the sequence is f1, vas_int_wr1, vas_int_wr2, and t3. The final duplicated insertion row in the stored solver model provides a rigid frame. It adds no physical guide. The [route inventory](../../route_configurations.csv) calls this version moving_via. Its six wraps are part of the tendon stiffness model. That field does not create a wrapping surface or identify the original 2019 rectus femoris cable hardware.

For the new cam test, I took the existing 20 mm cam contour, retained its fixed femoral entry, moved the origin and distal attachment, and let the contact solver remove unloaded points. The signed knee arm from −dL/dq ranges from +54.70 to +91.34 mm. The short change in the torque curve near −50° should be checked for contact discretization before fabricating a cam. This is a planar contact calculation. Cam thickness, friction, guide stiffness, and off-plane alignment still need a physical design.

![Previous seven-BPA cam trial with the moved tibial insertion](cam_path.png)

[Contact coordinates at each angle](cam_contacts.csv) · [Cam figure PDF](cam_path.pdf) · [Original eight paths with CrossPoints starred](../PathAudit/all_paths_crosspoints.png) · [Image edit record](../PathAudit/image_edits.txt)

## 3. Space for the leg BPAs

All 72 rotations of the original three bundles failed the initial CAD test. In the diagnostic layouts, a pelvis vertex entered the vastus envelope by 14.00 mm, a shank vertex entered the hamstring envelope by 17.21 mm at −110°, and the calf bank intersected its own shank envelope by 4.16 mm. These are sampled vertex-to-BPA gaps for a conservative full-length cylinder with rounded ends. [CAD witnesses](pack_witnesses.csv)

I moved the BPA bays outward, tried different rows and inclinations, split the hamstrings into smaller groups, and reopened the calf placement. With the initial calf held fixed, none of the 108 retained hamstring groups fit alongside it. Freeing the calf allowed ten hamstring BPAs, then two individually placed lines filled the remaining spaces. Of 11 desired calf lines, seven fit in the final sampled arrangement. This is a partial layout. No optimality or impossibility claim follows from the four unplaced BPAs.

A 10° grid missed a close approach at −115°. On the 1° grid the original H5–G1 gap was 2.39 mm at the predicted peak diameters, and 0.82 mm at the full 38 mm diameter. At 38 mm, 21 BPA pairs fell below the 3 mm design allowance. I solved a linear program for small translations of all 26 BPA axes and checked the resulting coordinates again. The largest move was 6.88 mm. The 121 poses, 325 pair minima, and 3,146 per-pose boxes repeated exactly in another process.

| Right-side group | Located / wanted | Minimum lower bound to included CAD surfaces at 38 mm | Closest body |
|---|---:|---:|---|
| Vastus intermedius | 7/7 | 1.38 mm | Pelvis |
| Hamstrings | 12/12 | 1.27 mm | Shank |
| Medial gastrocnemius | 7/11 | 1.86 mm | Shank |

The smallest right-side BPA gap was 3.20 mm. The check covered the included right-side and pelvis meshes, with hip and ankle neutral. It used distances to triangle surfaces. There was no solid-containment proof. At neutral the hip centers are 130 mm apart. Eight BPAs extend past the median plane. Mirroring across that plane creates 15 overlapping right–left pairs and 20 pairs with less than 3 mm clearance. **Reject this layout for bilateral installation.** The coordinates and boxes are starting points for the next solve.

![Transverse sections and H5–G1 clearance](packaging.png)

[Figure PDF](packaging.pdf) · [Local BPA coordinates](repaired_mounts.csv) · [Exclusion boxes in the right thigh frame](repaired_boxes.csv) · [All BPA pairs](repaired_pairs.csv) · [Neutral mirror check](mirror_screen.csv) · [Proposed next solve](PACKAGING_PROPOSAL.md)

## 4. Erector spinae

I kept extension from −20° to +15° and lateral bending from −15° to +15° at zero axial rotation. This is the two-axis check in the OpenSim lumbar frames. The previous [three-axis length audit](../PathAudit/length_extrema.csv) identified these two axes as the dominant pair. The AARL knee registration does not register the torso.

| Design | Grid | All lines active | Both signed torques met | Finding |
|---|---:|---:|---:|---|
| Original four 20 mm actuators | 4,331 | 3,493 | 2,624 | 81.02% active and 61.32% meeting both by angle area |
| Six identical copies on a common route | 4,331 | 4,331 | 4,331 | Failed the 195-pose bone allowance by 12.47 mm |
| Six separate lines on two rails | 4,331 | 4,331 | 4,331 | Model needs a 58–65 mm initial length deficit |
| Same rails, shorter BPAs | 195 | 195 | 195 | Matched the dense loaded calculation |
| Same rails, BPAs sized to reach the longest pose | 195 | 175 | 0 | Up to 7.00 mm of BPA overlap |

The four-line percentages use trapezoidal area weights at the grid boundaries. The six independent lines occupy a 2 × 3 pattern with 32 mm pitch at each end. Five lines use 2:1 travel, and hole 5 uses 3:1. The search tested mounting patterns, travel ratio, and initial length deficit, sizing each BPA and tendon within their original bounds. It stopped at the first coarse layout meeting both torque targets with positive bone margin and zero overlap. The minimum extension and bending surpluses were +3.03 and +28.13 N·m. The minimum modeled bone clearance exceeded the 1 mm allowance by 3.30 mm, but BPAs 3 and 6 were only 1.01 mm apart at +15° extension and +15° bending.

At the longest pose, subtract both 8 mm fittings, the 3.937 mm model offset, the resting BPA length $L_0$, and the tendon length from the centerline length. The remainder was **58 mm on five lines and 65 mm on one**. Pulley travel is zero at that reference pose. The calibrated effective compliance accounts for nearly all the difference in the loaded equations. This calculation gives no evidence that the hardware can take up that much length during installation.

To isolate this effect, I increased the resting length of each BPA by that shortfall while holding the tendons, mounts, travel ratios, and pressure fixed. The paired 195-pose comparison repeated exactly. The longer BPAs lost the combined torque target at every pose, with as much as 24.61 mm of axial interference. The rails need a separate take-up mechanism or a new mounting geometry before they can be recommended.

![CAD and lumbar installation checks](clearance_and_fit.png)

[Rail dimensions](lumbar_mounts.csv) · [Torque, tension, length, and strain by pose](lumbar_angles.csv) · [Pair gaps](lumbar_pairs.csv) · [Installation dimensions](installation.csv) · [Paired test](installation_poses.csv) · [Figure PDF](clearance_and_fit.pdf)

Only these four groups were re-solved. The earlier soleus, tibialis posterior, gluteus maximus, and adductor magnus data remain unchanged. This pass did not change the 27-site inventory, the CAD model, or the dissertation.
