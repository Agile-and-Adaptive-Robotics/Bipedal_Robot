# Right erector spinae and leg routing checks

**[Right-side torque maps with normal and crouch gait boxes](GaitBoxes/Right_side_torque_and_gait.pdf)** · [Knee landmarks, both gastrocnemius heads, and muscle target definitions](GaitBoxes/SUMMARY.md).

**[Verified CrossPoints and fixed tibial insertion](FRAME_CHECK.md)** · [Eight paths with the AARL cam](eight_paths_verified.png) · [Earlier survey knee guides](signs_guides.png) · [Robot knee and installation checks](../Recheck/SUMMARY.md). A star marks the first point in a different body frame on each path with more than two points. The semimembranosus path has two changes of frame.

**Flexion/extension and lateral bending account for 97.3% of the full length excursion.** With the four saved 20 mm actuators, both signed torque targets were met over 61.32% of this two-axis range. The earlier 31/31 test covered the extension axis alone.

## Which motions change length?

The Routing27 limits are −20° to +15° for lumbar extension and ±15° for lateral bending and axial rotation. The coordinate order below is extension, bending, rotation. Unused coordinates are zero. The stock route uses the Gait2392 attachments. The optimized route uses the saved 20 mm design.

| Motion | Stock minimum to maximum (mm) | Optimized minimum to maximum (mm) | Optimized travel (mm) |
|---|---:|---:|---:|
| Flexion/extension | 137.73–162.93 | 153.98–184.69 | 30.71 |
| Lateral bending | 138.75–158.60 | 149.74–185.43 | 35.69 |
| Axial rotation | 147.92–152.91 | 168.43–171.08 | 2.65 |
| Extension and bending | 126.64–171.30 | 135.45–201.13 | 65.68 |
| Extension and rotation | 136.29–166.28 | 153.28–186.30 | 33.02 |
| Bending and rotation | 136.00–160.58 | 149.67–188.20 | 38.53 |
| All three | 124.49–173.27 | 134.86–202.38 | 67.53 |

The shortest optimized path occurred at (+15°, +15°, −8.46°) and the longest at (−20°, −15°, +15°). The search used a 1° grid of 34,596 poses per route followed by bounded refinement. OpenSim verified the lengths and signed moment arms at the extrema. This is geometric length along the route before compliance.

![Right erector spinae attachments at the two extremes and neutral, with force and torque maps](lumbar.png)

## What the four actuators deliver

The MATLAB compliant model used the saved 114.88 mm resting length, 9.68 mm tendon, 1:1 transmission, and 620 kPa. The human target is the original campaign's maximum active isometric force estimate times the stock signed moment arm at each pose. It uses a rigid tendon and the OpenSim active force–length curve, excluding passive force. All nine archived extension torque targets agreed within 0.000001 N·m.

| Criterion | Poses out of 4,331 | Angular area |
|---|---:|---:|
| Active tension | 3,493 | 81.02% |
| Extension torque met | 2,624 | 61.32% |
| Lateral bending torque met | 3,465 | 80.52% |
| Both torques met at the same pose | 2,624 | 61.32% |

The maps use 0.5° spacing, with axial rotation fixed at 0°. Area estimates give boundary points half weight on each axis. At 1° resolution the simultaneous estimate was 61.52%. Each pass requires feasible positive tension with contraction within 0–24% and torque in the target direction at least as large as the target, within 0.000001 N·m. This measures capacity. It does not establish exact two-axis tracking with a single pressure command.

- Along zero bending, all 71 poses met both targets.
- At (−20°, −15°, 0°), the model marked the line slack and returned zero usable tension. The targets were 67.25 and 58.03 N·m. This flag accounted for all 838 inactive samples.
- At (+15°, +15°, 0°), 1,165 N of tension produced 62.12 of 107.27 N·m in extension and 84.19 of 98.73 N·m in bending. This end has a force deficit.

With identical independent parallel lines, scaling the saved single-line torque gives 61.32%, 76.96%, 80.50%, and 81.02% simultaneous coverage for 4, 5, 6, and 7 units. Counts 8 through 12 give the same 81.02%. Address travel and mounting geometry before adding further units.

## Signed moment arms

![Ankle origin comparison and vastus intermedius paths, with signed curves](signs.png)

The earlier summary measured positive in the direction of the human torque target. The table below keeps the coordinate signs. Means use the original trapezoidal weights.

| Muscle and coordinate | Starting arm (mm) | Optimized arm (mm) | Stock OpenSim (mm) |
|---|---:|---:|---:|
| Medial gastrocnemius, ankle, survey projection | +8.36 | −29.51 | −44.29 |
| Medial gastrocnemius, knee, OpenSim with survey attachment | −14.31 | −21.53 | −17.73 |
| Vastus intermedius, knee, survey projection | −6.53 | +54.58 | +35.33 |

Negative ankle torque produces plantarflexion. The survey used the ankle origin for the medial gastrocnemius insertion. The corresponding OpenSim starting path on the talus agreed within 0.01 mm in the mean. The starting survey arm had the wrong sign at 17 of 25 poses. Moving the same local coordinates to the calcaneus translates the attachment by (−48.77, −41.95, +7.92) mm in the talus frame. The starting mean becomes −44.18 mm, negative at all 25 poses. The optimized mean becomes −76.55 mm. The optimized heel point lies beyond the bone in the projection. Under this alternate attachment assumption both paths passed the 25 ankle torque tests with the saved 12 units. This sensitivity test changes the physical attachment. A buildable heel mount still needs to be specified. The ankle result does not certify knee torque.

The vastus intermedius starting path reverses at deep flexion. The optimized survey path stays positive over the five samples. The signed OpenSim moment arms for the two simplified paths average +2.59 and +64.41 mm. OpenSim includes knee translation, whereas the survey projects about the joint axis. The stock muscle also uses different guide points.

## How many 20 mm actuators?

The original conversion set four units per former 40 mm actuator. The separate count test held routing, travel ratio, resting BPA length $L_0$, and tendon length fixed and tested 1 through 12 units against each original torque target.

| Right-side muscle | Saved count | Smallest count passing all sampled poses | Poses |
|---|---:|---:|---:|
| Semimembranosus | 8 | 7 | 25 |
| Vastus intermedius | 4 | 5 | 5 |
| Soleus | 8 | 8 | 25 |
| Medial gastrocnemius, survey ankle | 12 | 8 | 25 |
| Tibialis posterior | 4 | 4 | 25 |
| Gluteus maximus | 12 | 12 | 15 |
| Adductor magnus | 12 | 10 | 15 |

The four changed counts repeated exactly in a fresh MATLAB process. The table gives sampled minima with the existing geometry. Packaging, clearance, and loads on shared mounts remain unchecked. The verified design files are unchanged.

![Seven survey paths and the saved AARL cam at neutral](eight_paths_verified.png)

The [historical survey](all_paths.png) used simplified vastus guides. See the [frame and tendon comparison](frame_and_tendon.png) for the effect of restoring the saved cam insertion.

## Files and reproduction

Open [lumbar_paths.osim](lumbar_paths.osim) or [path_comparison.osim](path_comparison.osim) with the OpenSim geometry search path enabled. The blue and orange paths are visual centerlines. The actuator dynamics were evaluated in MATLAB. The ankle-centered medial gastrocnemius paths are visible by default in the full comparison.

- [Length extrema](length_extrema.csv), [full grid](lengths_3d.npz), [torque and tension per pose](lumbar_2d.csv), and [lumbar count estimates](lumbar_counts.csv)
- [Signed moments](moment_arms.csv), [means](moment_summary.csv), [heel test](heel_check.json), [count screen](leg_counts.csv), and [fresh verification](leg_check.csv)
- Run paths.py with the myo Python environment, then audit_lumbar, count_screen(false), and heel_check in MATLAB. Run count_screen(true) in a fresh MATLAB process. Run coverage.py and show_paths.py with myo to summarize and plot.

