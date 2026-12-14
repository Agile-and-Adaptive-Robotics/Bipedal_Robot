# Right-side torque maps and knee landmarks

[Complete 36-page PDF](Right_side_torque_and_gait.pdf) · [Detailed two-axis and heel comparisons](detail.pdf) · [27-route survey](survey.pdf) · [Adductor definition check](adductor_margin.pdf)

Page 2 shows the knee at home. Pages 3–6 compare the OpenSim target, the BPAs, and the torque surplus for both axes. Pages 7–8 compare both gastrocnemius insertions. Page 9 holds BPA geometry fixed and changes the adductor target. For a survey actuator numbered $i$, turn to page $9+i$.

## 1. Which point locates the knee?

The earlier −0.93 mm reported along the anterior axis was the difference between **two origins**, the CAD shank frame and the Gait2392 tibia frame. I used the wrong landmark for the question about the upper posterior femoral pivot. An axis swap is unnecessary. Both home transforms have identity orientation relative to the thigh. The axes are anterior $x$, superior $y$, and right $z$. All entries below use the same sagittal projection relative to the hip, with hip and knee at 0°.

| Point | x (mm) | y (mm) | x relative to Gait2392 tibia (mm) |
|---|---:|---:|---:|
| Gait2392 tibia origin | −4.50 | −395.82 | 0 |
| Gait2392 instantaneous center of rotation (ICR) | −8.46 | −401.47 | −3.96 |
| MATLAB cam ICR | +21.09 | −417.28 | +25.59 |
| MATLAB tibial datum at $\theta_1$ | −6.31 | −442.81 | −1.81 |
| CAD upper posterior femoral pivot, identified by position as $\theta_3$ | +17.35 | −440.40 | +21.85 |
| CAD shank origin | −5.43 | −478.88 | −0.93 |
| CAD ICR | +24.18 | −461.91 | +28.68 |

The CAD model labels the upper posterior joint front_r_joint. Its link runs forward to the anterior shank pin. The two crossed links kept constant lengths across all 241 saved poses. Their intersection at home also reproduced the CAD ICR computed from the shank velocity. Comparing ICR with ICR gives +32.64 mm anterior for CAD and +29.55 mm for MATLAB relative to Gait2392. These values describe different models and different comparisons. The current files establish the present offsets. They do not date an earlier version in which the pivot coincided with the OpenSim origin.

[Diagram](knee_home.png) · [Home coordinates](knee_landmarks.csv) · [CAD source and hash](../../Recheck/registration.json) · [MATLAB transform builder](../../../../../buildKneeExtContext20mm.m)

For a point fixed on the tibia, the [MATLAB calculation](knee.py) uses the same chain as the cam builder. With $F$ the femur frame and $K$ the moving ICR frame,

$$
{}^F \mathbf p(\theta)= {}^F T_K(\theta)\ {}^K T_{\theta_1}(\theta)\ {}^{\theta_1}\mathbf p .
$$

At home, the two translations are $(21.09,-417.28)$ and $(-27.40,-25.53)$ mm. The product puts the tibial origin at $(-6.31,-442.81)$ mm. The last vector stays constant in tibial coordinates. I checked the matrix product, the inverse transformation, and the stored tibial insertion at all 100 MATLAB poses. A different fixed datum works if all coordinates and transforms change consistently.

Matching the CAD and MATLAB shank origins at home by a constant translation leaves a [residual displacement](home_alignment_residual.csv) reaching **10.17 mm at −120°**. The two sets of poses are not interchangeable by a single home translation. The [AARL recheck](../../Recheck/legPaths.m) used the moving CAD shank transform after fitting the home offset. Its static results depend on that choice of linkage and registration. This audit did not relocate hardware or overwrite the saved designs.

For a smooth tensile route with $\theta$ in radians, the signed generalized moment arm is $r=-\partial L_{mt}/\partial\theta$ with the other independent angles held fixed. Its torque is $\tau=F r$. The moving tibial origin therefore contributes to the derivative. For medial and lateral gastrocnemius, semimembranosus, and vastus intermedius, the largest difference between a central difference with a $10^{-5}$ rad step and OpenSim computeMomentArm was **0.000203 mm or less** over 20 checks. This verifies the sampled stock paths. The historical survey uses a projected line torque for the BPAs. The later robot calculations use the angular derivative for the rolling knee. [20 comparisons](moment_arm_check.csv)

## 2. Which routes omitted the heel translation?

I checked all 12 foot routes in both archived versions against the original attachment coordinates and the saved MATLAB transforms at 25 poses each. The [point-by-point inventory](foot_frames.csv) identifies every source point. The same ankle-to-calcaneus translation was missing only for **medial and lateral gastrocnemius** in the reduced survey. The original 2019-style [calf equations](../../../../../../../../tmp/old_code_copy_20261022/bipedal_kinematics_calves.m) include the subtalar transform for both heads. The [original attachment file](../../../../../../../../tmp/old_code_copy_20261022/AttachPoints_Robot.m) defines their common insertion a1 in the calcaneus.

At neutral subtalar angle, a1 is $(0,31,-5)$ mm in the calcaneus and $(-48.77,-10.95,2.92)$ mm relative to the talus. Using the same three numbers in both frames moves the endpoint by **64.82 mm**. The [survey builder](../../../../../../../../tmp/paper_bridge/capability_table_20261022/biPulleySpecsFromMasters_20261023.m) omitted that offset when reducing the two gastrocnemius routes to knee and ankle motion.

| Routes | Treatment of the offset |
|---|---|
| Medial and lateral gastrocnemius | The survey omitted the shift. Restore it once with subtalar angle fixed at 0°. |
| Soleus, tibialis posterior and anterior, and peroneus brevis, longus, and tertius | The subtalar joint already includes it. |
| Flexor and extensor digitorum longus and flexor and extensor hallucis longus | The calcaneal guides and MTP pivot already include the shift at neutral subtalar angle. |

[Medial comparison](heel_medial.png) · [Lateral comparison](heel_lateral.png) · [Lateral data](lateral_heel.csv) · [Fresh MATLAB verification](lateral_repeat.log)

The 12-BPA medial redesign met **25/25** ankle torque targets in both frame tests. The three-BPA lateral design improved from **5/25 to 13/25**. In the remaining 12 corrected poses, the solver excluded the configuration and assigned zero usable torque. A positive raw force at the contraction boundary cannot count as a valid result. The [lateral test](lateral_heel.m) held all other parameters fixed and reproduced its entire table exactly in a separate MATLAB process. The separate 11-BPA AARL medial route already includes the heel displacement and uses a different target, transmission, and grid. The archived survey values remain visible for comparison.

## 3. How to read the gait boxes

The numeric rows of the [OpenSim Tutorial 1 motions](../../../../../../../../Solid_Models/OpenSim/Gait2392_Robotbody/Tutorial1) match the local OpenSim 4.6 example files. I used the right-side channels and the lumbar coordinates for each file independently. The plots preserve the signed angles and show all five sets of extrema. A corner of a range box can combine angles reached at different times. The plots assess static torque capacity. They do not estimate the torques required during walking.

| Motion | Numeric samples | Lumbar outside grid | Hip and knee outside grid | Knee and ankle outside grid |
|---|---:|---:|---:|---:|
| Normal | 51 | 0 | 5 | 0 |
| Crouch 1 | 119 | 0 | 0 | 77 |
| Crouch 2 | 101 | 5 | 0 | 0 |
| Crouch 3 | 101 | 30 | 0 | 0 |
| Crouch 4 | 101 | 95 | 0 | 81 |

The table counts actual samples outside the two-dimensional limits on pages 3–6. Crouch 1–3 headers each state 120 rows. The files contain 119, 101, and 101 numeric rows respectively. No samples were filled in. The normal hip minimum is −16.82° against a −15° test limit. Crouch 1 and 4 reach +34.16° and +29.48° at the ankle against a +20° limit. Crouch 4 lumbar bending reaches +24.92° against +15°. The lumbar torque maps hold axial rotation at 0°. The files omit subtalar and MTP angles, so nine survey figures show only ankle extrema. No zero-angle excursions were invented.

[All extrema](gait_ranges.csv) · [Counts by axis](range_check.csv) · [Four-BPA lumbar](lumbar_four.png) · [Six-BPA lumbar](lumbar_six.png) · [Hamstrings](hamstrings.png) · [Medial gastrocnemius](medial_aarl.png)

The survey uses 5 × 5 samples. Colors extend to the midpoint between samples and stop at the tested limits. Gray marks untested, excluded, or unusable values. Dots mark the sampled locations. The hip mask excludes 10 of 25 combinations for each hip route. The torque tables retain raw values and separate usability flags. For four routes, the BPA model held the secondary axis fixed while the reference varied it. These are biceps femoris short head, vastus intermedius, soleus, and psoas. A horizontal or vertical band of constant torque can therefore reflect the chosen model.

## 4. What the BPA targets represent

The comparison uses the saved target arrays and their source definitions. I checked all 675 values against both archived sets of 27 MATLAB results and the seven replacement leg and hip designs. The newer lumbar surface is shown separately. The [target inventory](targets.csv) separates the OpenSim muscles from the legacy maximum-force field used for sizing. The [surface file](torque_surfaces.csv) includes the unmodified targets, baseline, historical optimized, and displayed BPA torques.

The [KompareXXVII target generator](../../../../../../../../tmp/paper_bridge/capability_table_20261022/gen_human_surfaces_2d_20261023.py) uses $\tau_H=\sum_i F_{\max,i} r_i$. Twenty-five routes use a single named muscle. Gluteus maximus and adductor magnus each sum the three compartments of the corresponding anatomical muscle. The [AARL paired-axis generator](../../../../../Functional_Routing_20261027/campaign_20261103/fr_remainingTargets.py) also multiplies by active force as a function of muscle length. Its hamstring trial sums semimembranosus and semitendinosus. The calf and cam checks use individual medial gastrocnemius and vastus intermedius targets.

| Survey route | OpenSim target | Target sum of maximum forces | Legacy sizing field |
|---|---|---:|---:|
| Semimembranosus | semimem_r | 1,288 N | 1,698 N |
| Vastus intermedius | vas_int_r | 1,365 N | 4,530 N |
| Gluteus maximus | glut_max1_r + glut_max2_r + glut_max3_r | 1,944 N | 5,047 N |
| Adductor magnus | add_mag1_r + add_mag2_r + add_mag3_r | 1,212 N | 2,268 N |

The separate [Routing27 map](../../../../../Routing27_v2/actuator_map_27.json) uses the add_mag3_r route as the first seed choice. The [functional routing target called add_mag3](../../../../../Functional_Routing_20261027/campaign_20261103/targets_v2/add_mag3_signed_targets.json) sums all three magnus compartments plus longus and brevis. Gracilis has its own route. A route name alone cannot identify the torque objective.

[Adductor comparison](adductor_margin.png) · [Numerical test](adductor_check.csv) · [OpenSim calculation](adductor.py)

Holding the 12-BPA design, survey force convention, and domain fixed isolates the effect of membership. At neutral hip angles, the targets are 17.31 N·m for compartment 3, 69.93 N·m for all of magnus, and 139.71 N·m with longus and brevis added. Neutral is an additional human reference point. The BPA was scored only at the 15 allowed grid locations. The three-compartment calculation reproduced every saved survey target to within $5\times10^{-10}$ N·m.

| Assumed target | Passed | Smallest signed surplus |
|---|---:|---:|
| Magnus 3 alone | 14/15 | −124.17 N·m |
| All three magnus compartments, as saved | 15/15 | +16.81 N·m |
| Magnus plus longus and brevis | 12/15 | −53.84 N·m |

Magnus 3 alone changes sign at −45° adduction and 110° flexion. Its target there is −3.98 N·m while the BPAs produce +120.19 N·m. For the five-muscle comparison the largest deficit is at +20° adduction and −15° flexion. This is a membership sensitivity test. The separate functional routing objective uses its own grid and force–length model.

## Files and calculation order

[Audit and extraction](audit.py) · [Knee check](knee.py) · [Torque maps](plots.py) · [Alternative targets](compare_targets.py) · [PDF assembly](package_plots.py) · [Checkpoint](CHECKPOINT.md)

The scripts read the surrounding repository, the archived calculation sources in tmp, and the CAD file whose hash is stored in registration.json. For reproduction, use the myo environment on easteregg2. Run audit.py, knee.py, and adductor.py. For a new lateral check use lateral_heel(false) and lateral_heel(true) in separate MATLAB processes. Run plots.py detail, plots.py survey, compare_targets.py, and package_plots.py. The latter uses pdfunite and pdftotext. No optimizer is run by the plotting scripts.
