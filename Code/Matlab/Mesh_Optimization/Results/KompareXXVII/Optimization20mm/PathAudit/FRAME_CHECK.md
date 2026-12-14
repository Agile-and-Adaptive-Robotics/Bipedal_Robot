# Which guide crosses the joint?

The star marks the **first point attached to the next body** on a path with more than two points. The segment *leading to* that point spans the joint. The star can lie well away from the pivot. P denotes pelvis, F femur, and T tibia. Numbers follow the path from its origin.

[Eight paths as a PDF](eight_paths_verified.pdf) · [Coordinates in each body frame](route_frame_points.csv) · [Motion of every segment](segment_motion.csv) · [Cam contacts](cam_frame_points.csv)

![Seven OpenSim paths and the saved knee cam](eight_paths_verified.png)

## Which segments change length?

In [OpenSim](path_comparison.osim), I moved the right hip and knee separately from neutral. Each row lists the change of that segment in the optimized survey. All other segments of these two paths stayed constant to within 0.000001 mm. The frame changes also agree with the MATLAB route indices.

| Path | Segment spanning the joint | Hip +30° only (mm) | Knee −45° only (mm) |
|---|---|---:|---:|
| Gluteus maximus | P2 → F3 ★ | +34.538 | 0 |
| Semimembranosus | P1 → F2 ★ | +25.879 | 0 |
| Semimembranosus | F3 → T4 ★ | 0 | −11.170 |

Gluteus maximus follows P1 → P2 → F3 → F4 → F5. The first two points move with the pelvis. The transition to the femur occurs at F3, the guide near the hip.

Semimembranosus follows P1 → F2 → F3 → T4 → T5 → T6. The survey really did place F2 far down the femur. Its hip-relative coordinates were (−29.02, −237.26, −36.14) mm. In the [AARL hamstring design](../Recheck/semi_summary.json) with a 2:1 transmission, F2 is at (−84.04, −60.00, −33.00) mm. The two vertical distances below the hip are 237.26 and 60.00 mm. The second design combines semimembranosus and semitendinosus. The left panel below compares the locations in their respective hip frames at neutral.

## Vastus intermedius on the AARL knee

The eight-path figure uses the [saved two-BPA cam geometry](../../../Vas_Pam_20mm_Result_cam_20261014_0416.mat) for the knee. The [contact solver](../../../../buildDistalRingLocation20mm.m) uses the cam contour and the tibial insertion. There is no OpenSim patella in this route. Rows 1–5 belong to the femur and rows 6–9 to the tibia. Row 6 is the stored CrossPoint. It is active at −120°. At 0° in the optimized design, row 6 coincides with active contact T7. T9 is the fixed insertion at (34.420, −197.096, 0) mm in the local tibial frame t1. Both starting and optimized paths use that insertion.

The [later seven-BPA trial](../Recheck/cam_G3.csv) targeted individual vastus intermedius and allowed the optimizer to move T9 to (9.420, −213.556, 0) mm. That displacement was 29.93 mm. The following comparison restores the saved T9 while retaining the AARL knee motion, femoral guide, origin, 3:1 travel ratio, 620 kPa pressure, and seven 20 mm BPAs. It tests the signed isometric knee extension torque at 1° increments from −120° to 0°.

![The first femoral guide, tibial insertion, and torque response to two tendon lengths](frame_and_tendon.png)

[Comparison as a PDF](frame_and_tendon.pdf) · [MATLAB calculation](cam_fixed_insertion.m) · [Knee transforms and target interpolation](../Recheck/legPaths.m)

| Insertion | Tendon length (mm) | Active poses | Torque targets met | Minimum surplus (N·m) | Fresh repeat |
|---|---:|---:|---:|---:|---|
| [Earlier moved T9](../Recheck/cam_G3.csv) | 566.373 | 121/121 | 121/121 | +4.087 | Exact |
| [Saved T9, same tendon](cam_fixed_insertion.csv) | 566.373 | 108/121 | 38/121 | −40.948 | [Exact](cam_fixed_repeat.log) |
| [Saved T9, shorter tendon](cam_fixed_cable.csv) | 538.815 | 121/121 | 121/121 | +4.088 | [Exact](cam_fixed_cable_repeat.log) |

With the longer tendon, the required contraction was infeasible at −12° through 0°. The crosses in the plot flag those poses. Each active pose uses seven identical independent lines. The model assigns zero capacity to infeasible poses. The target comes from 61 OpenSim samples interpolated to the test angles.

### Why one length correction worked

$L_{mt}$ is the full routed pathway length, $L_m$ is the current length of a BPA, and $L_0$ is its resting length. With contraction fraction $\varepsilon$, $L_m = L_0(1-\varepsilon)$. The tendon length is a separate parameter.

T8 and T9 move together on the tibia. Restoring T9 changes the length of their segment by the same amount at every knee angle $\theta$.

$$
\Delta L_{mt} =
\lVert \mathbf p_{9,\mathrm{saved}}-\mathbf p_8\rVert -
\lVert \mathbf p_{9,\mathrm{moved}}-\mathbf p_8\rVert
= -27.558169\ \mathrm{mm}.
$$

The knee moment arm $-dL_{mt}/d\theta$ is unchanged. I applied that same signed correction to the tendon length, giving $566.373098 - 27.558169 = 538.814929$ mm. No search was needed. The single change restored the contraction range. With the saved insertion, $L_{mt}$ ranged from 700.126 to 838.089 mm, $L_0$ was 257.652 mm, and $L_m$ ranged from 207.818 to 228.488 mm. The smallest surplus occurred at −52° where the model produced 58.263 N·m against a 54.175 N·m target.

**Scope.** These calculations check planar kinematics and static torque capacity. The cam contacts follow the existing guide model. The seven copies share the same calculated line geometry. The [packaging study](../Recheck/SUMMARY.md) predates this change. Fitting clearance, distinct routing for all seven lines, cam thickness, friction, and bilateral installation remain to be verified.

### Reproducing the checks

From this directory, run frame_routes.py and compare_frames.py in the myo environment to check the saved geometry and data and produce both figures. The [frame script](frame_routes.py) verifies both survey paths and both 100-pose cam paths. The [comparison script](compare_frames.py) checks all 121 paired rows. CSV suffixes m and mm specify units. L0_m stores $L_0$ in metres.

For a new MATLAB calculation in a copy of the results tree, run cam_fixed_insertion(false,false) first and cam_fixed_insertion(false,true) second. Each second argument selects whether to correct the tendon length. Use true as the first argument in a fresh process for each verification. The second calculation reuses the saved fixed-insertion geometry. Verification compares the geometry and results with the saved MATLAB arrays.
