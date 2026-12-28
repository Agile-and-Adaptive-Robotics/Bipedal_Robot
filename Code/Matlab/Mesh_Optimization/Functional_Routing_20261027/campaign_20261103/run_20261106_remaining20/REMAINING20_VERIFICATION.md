# Remaining 17 groups · 20 mm search

The tibia-down designs retain their previous checkpoints. The remaining groups were searched in rigid and compliant branches with independent actuator load paths. Local constraints were rechecked without selecting a final cross-group layout. The knee uses registered robot t1 motion. Sheave counts for gains above one are topology estimates.

The primary table uses the group target. The named-target CSV gives each human constituent separately on the same primary sweep. The attachment-movement CSV gives each movable nominal route point's displacement in its owning frame.

Local checks pass in 11 of 34 branch results.

| Group | Branch | BPAs | Sheaves | Primary target met | Coupled targets met | No force, worst sweep | No force, coupled | Bone margin | Local checks |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| add_mag3 | compliant | 1 | 0 | 0.0% | — | 0.0% | — | -0.3 mm | bone_exclusion |
| add_mag3 | rigid | 2 | 2 | 0.0% | — | 0.0% | — | +1.8 mm | pass |
| bifemlh | compliant | 1 | 2 | 3.2% | 31.4% / 40.8% | 3.0% | 3.0% | -19.4 mm | bone_exclusion, coupled no-force poses, coupled bone exclusion |
| bifemlh | rigid | 1 | 0 | 12.9% | 13.0% / 18.9% | 23.1% | 23.1% | -35.3 mm | bone_exclusion, coupled no-force poses, coupled bone exclusion |
| bifemsh | compliant | 1 | 2 | 12.9% | — | 0.0% | — | +4.8 mm | pass |
| bifemsh | rigid | 1 | 1 | 16.1% | — | 0.0% | — | -4.9 mm | bone_exclusion |
| ercspn | compliant | 1 | 0 | 0.0% | — | 0.0% | — | +7.5 mm | pass |
| ercspn | rigid | 1 | 0 | 0.0% | — | 0.0% | — | +2.9 mm | pass |
| extobl | compliant | 1 | 2 | 0.0% | — | 0.0% | — | +8.7 mm | pass |
| extobl | rigid | 5 | 0 | 100.0% | — | 0.0% | — | -13.4 mm | within_group_bpa_overlap, bone_exclusion |
| glut_max3 | compliant | 3 | 3 | 12.9% | — | 0.0% | — | -0.0 mm | pass |
| glut_max3 | rigid | 3 | 3 | 35.5% | — | 0.0% | — | +6.7 mm | pass |
| grac | compliant | 1 | 2 | 100.0% | 100.0% / 100.0% | 0.0% | 0.0% | +5.9 mm | pass |
| grac | rigid | 1 | 1 | 51.6% | 42.0% / 97.6% | 2.4% | 2.4% | +1.4 mm | coupled no-force poses |
| iliacus | compliant | 1 | 2 | 25.8% | — | 0.0% | — | +0.9 mm | pass |
| iliacus | rigid | 1 | 2 | 19.4% | — | 0.0% | — | +0.1 mm | pass |
| intobl | compliant | 1 | 0 | 0.0% | — | 0.0% | — | +25.5 mm | pass |
| intobl | rigid | 3 | 0 | 0.0% | — | 0.0% | — | +15.8 mm | within_group_bpa_overlap |
| lat_gas | compliant | 1 | 0 | 0.0% | 0.0% / 0.0% | 100.0% | 100.0% | -32.5 mm | tx_infeasible_cells, invalid_torque_cells, bone_exclusion, coupled no-force poses, coupled bone exclusion |
| lat_gas | rigid | 1 | 2 | 0.0% | 0.0% / 0.0% | 100.0% | 100.0% | -33.6 mm | tx_infeasible_cells, invalid_torque_cells, bone_exclusion, coupled no-force poses, coupled bone exclusion |
| med_gas | compliant | 1 | 1 | 0.0% | 0.0% / 0.0% | 100.0% | 100.0% | -26.9 mm | tx_infeasible_cells, invalid_torque_cells, bone_exclusion, coupled no-force poses, coupled bone exclusion |
| med_gas | rigid | 1 | 1 | 0.0% | 0.0% / 0.0% | 100.0% | 100.0% | -26.1 mm | tx_infeasible_cells, invalid_torque_cells, bone_exclusion, coupled no-force poses, coupled bone exclusion |
| psoas | compliant | 3 | 6 | 77.4% | — | 0.0% | — | +1.9 mm | within_group_bpa_overlap |
| psoas | rigid | 1 | 2 | 25.8% | — | 0.0% | — | -0.7 mm | bone_exclusion |
| rect_fem | compliant | 1 | 0 | 0.0% | 0.0% / 0.0% | 100.0% | 100.0% | -5.8 mm | tx_infeasible_cells, invalid_torque_cells, bone_exclusion, coupled no-force poses, coupled bone exclusion |
| rect_fem | rigid | 1 | 2 | 0.0% | 0.0% / 0.0% | 100.0% | 100.0% | -6.2 mm | tx_infeasible_cells, invalid_torque_cells, bone_exclusion, coupled no-force poses, coupled bone exclusion |
| sar | compliant | 1 | 2 | 87.1% | 86.4% / 88.8% | 100.0% | 5.9% | -11.2 mm | tx_slack_cells, bone_exclusion, coupled no-force poses, coupled bone exclusion |
| sar | rigid | 1 | 2 | 90.3% | 87.0% / 85.2% | 100.0% | 9.5% | -13.9 mm | tx_slack_cells, bone_exclusion, coupled no-force poses, coupled bone exclusion |
| semimem | compliant | 1 | 2 | 0.0% | 3.6% / 9.5% | 7.1% | 7.1% | -0.1 mm | bone_exclusion, coupled no-force poses |
| semimem | rigid | 2 | 2 | 87.1% | 0.0% / 0.0% | 100.0% | 100.0% | +2.5 mm | tx_slack_cells, within_group_bpa_overlap, coupled no-force poses |
| tfl | compliant | 1 | 1 | 54.8% | 100.0% / 62.7% | 0.0% | 0.0% | -22.0 mm | bone_exclusion, coupled bone exclusion |
| tfl | rigid | 1 | 1 | 22.6% | 100.0% / 23.1% | 0.0% | 0.0% | -25.5 mm | bone_exclusion |
| vas_int | compliant | 16 | 32 | 3.2% | — | 0.0% | — | -23.4 mm | span_knee_pass1, bone_exclusion |
| vas_int | rigid | 6 | 12 | 0.0% | — | 0.0% | — | -32.8 mm | span_knee_pass1, bone_exclusion |

The 31-point primary sweeps use the recorded signed targets. The 13 × 13 coupled grids use stock OpenSim target torques. The general route search uses the existing case topology. The worst-sweep no-force fraction is the maximum across the individual sweeps and the coupled grid, where applicable. The following alternate mechanisms were tested separately.

## Search score and feasibility

The main objective uses the existing normalized signed torque deficit (weight 100), missed target coverage (40), torque shape (0.5), attachment displacement (2), lengthening (effective weight 4 by default, 8 for vasti and biceps long head, and 16 for gracilis), zero-primary-torque coverage (20), and baseline shortfall (50). The coupled search adds signed deficit (100), missed coverage (40), and search penalties for lost tension (1000) and negative bone or tendon margin (100,000 per meter). These weights rank candidates. Local acceptance uses the recorded tolerances for the home-pose side, tendon span, tension and stroke, within-group overlap, and bone clearance. Cross-group packaging was deferred. Tackle load estimates are sizing diagnostics. The baseline shortfall term uses the existing baseline data. The reported target percentages are relative to the human reference.

## Gastrocnemius with pinned active ends

Each line uses a femoral and a shank sleeve, a central knee tendon, and a foot tendon. The closure uses equivalent series length with force limited by the shorter active section. Knee and ankle torque use virtual work on the routed length.

| Group | Branch | Parallel lines | Sleeves per line | Travel gain | Knee met | Ankle met | No force | Sleeve–bone margin |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| lat_gas | compliant | 4 | 2 | 3 | 5.9% | 13.6% | 14.2% | +22.8 mm |
| lat_gas | rigid | 2 | 2 | 3 | 10.7% | 21.3% | 5.3% | +22.8 mm |
| med_gas | compliant | 4 | 2 | 3 | 7.7% | 4.1% | 0.0% | +27.5 mm |
| med_gas | rigid | 4 | 2 | 3 | 8.9% | 14.8% | 4.7% | +27.4 mm |

## Three separate vasti targets on the recorded cam

The cam screen reuses recorded contact geometry and solves a separate representative cable line for each target. The complete three-group hardware layout remains for packaging.

| Group | Branch | Knee met | No force | Sleeve bay or bone margin |
|---|---|---:|---:|---|
| vas_int_r | rigid | — | — | 228.4 mm available, 270.2 mm required |
| vas_int_r | compliant | — | — | 228.4 mm available, 270.2 mm required |
| vas_lat_r | rigid | — | — | 263.6 mm available, 270.2 mm required |
| vas_lat_r | compliant | — | — | 263.6 mm available, 270.2 mm required |
| vas_med_r | rigid | — | — | 236.4 mm available, 270.2 mm required |
| vas_med_r | compliant | — | — | 236.4 mm available, 270.2 mm required |

## Psoas–iliacus load-transfer point

- Compliant combined hip-flexion target attainment is 38.7%. Local constraints fail. Both lines transfer load at one femur-fixed point with independent tendon compliance.
- Rigid combined hip-flexion target attainment is 19.4%. Local constraints fail. Both lines transfer load at one femur-fixed point with independent tendon compliance.

## Rectus femoris cam rerun

The independent-line cam pilot is in the rectus_cam_independent folder. Its saved candidates recover tendon tension throughout the grid. Femoral sleeve clearance remains a blocker.

## OpenSim route preview

`whole_leg_route_preview.osim` reopened successfully and all 185 route points on the 34 overlays matched the saved native body frames and coordinates. The blue overlays are geometry previews. They include representative paths for proximal bundles, and the gray paths are the robotbody reference.
