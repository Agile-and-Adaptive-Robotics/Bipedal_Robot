# Whole-leg packaging verification

The search keeps the 27 right-side groups and their checkpoint actuator sizes and counts. The ankle starts from the previously coordinated separate-line geometry. Each search alternative moves native-frame mounts, staggers fittings, or changes bundle spread. Foot attachments stay fixed. Torque and inflation are solved again after changes.

| Branch | Groups clearing modeled checks | Sleeve-conflict pairs | Hardware-conflict pairs | Signed target poses met | Active force on primary sweep | Signed capacity retained |
|---|---:|---:|---:|---:|---:|---:|
| Rigid | 1 → 1 of 27 | 66 → 52 | 97 → 84 | 28.8% → 29.0% | 66.9% → 64.0% | 103.2% |
| Compliant | 2 → 2 of 27 | 46 → 31 | 85 → 76 | 38.6% → 39.5% | 88.5% → 86.5% | 99.2% |

Both layouts were replayed on 227 common poses, with knee motion bounded to −120° through 0°. A primary sweep also compares signed torque and force on 31 points per group. Signed capacity clips each point at its human target before averaging equally across groups. Retention compares packed and starting capacity.

The bone check uses the verified femur, tibia, and talus fields. The pelvis, trunk, calcaneus, and toes lack a verified signed surface field in this run. The CAD registration report gives station errors of 87.0 mm at the knee and 88.8 mm at the ankle. The rigid hardware envelopes are fitting, tackle, and stop proxies. OpenSim previews show nominal centerlines, with physical sleeves and cable envelopes in the packaging graphics. The packaged routes retain the general 27-group topology, including the combined vasti candidate and general gastrocnemius routes from the main checkpoints.

## Rigid

Groups clearing the modeled checks: ercspn.

Groups with no inflated sleeve overlap: ercspn, ext_dig, ext_hal, flex_dig, flex_hal, per_brev, per_tert, tib_ant.

| Group | Min. sleeve gap | Min. hardware gap | Torque target met | Active force | Failed checks |
|---|---:|---:|---:|---:|---|
| add_mag3 | -27.0 mm | -42.2 mm | 0.0% | 100.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| bifemlh | -30.3 mm | -45.5 mm | 22.6% | 100.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| bifemsh | -20.0 mm | -47.2 mm | 29.0% | 96.8% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| ercspn | +18.0 mm | +11.8 mm | 0.0% | 100.0% | no_force_poses |
| ext_dig | +17.3 mm | +1.8 mm | 0.0% | 0.0% | tendon_span_mm, foot_occupancy_mm, no_force_poses |
| ext_hal | +15.1 mm | -8.8 mm | 100.0% | 100.0% | hardware_gap_mm, cable_gap_mm, no_force_poses |
| extobl | -17.4 mm | -12.1 mm | 90.3% | 100.0% | sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| flex_dig | +18.0 mm | +1.1 mm | 0.0% | 0.0% | foot_lead_mm, foot_occupancy_mm, cable_gap_mm, no_force_poses |
| flex_hal | +4.2 mm | -19.2 mm | 61.3% | 100.0% | foot_lead_mm, foot_occupancy_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| glut_max3 | -30.3 mm | -42.9 mm | 35.5% | 87.1% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| grac | -23.2 mm | -41.9 mm | 51.6% | 100.0% | sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| iliacus | -23.1 mm | -41.9 mm | 19.4% | 100.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| intobl | -18.0 mm | -19.2 mm | 0.0% | 100.0% | sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| lat_gas | -35.1 mm | -44.0 mm | 0.0% | 0.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| med_gas | -35.1 mm | -44.0 mm | 0.0% | 0.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| per_brev | +18.0 mm | -22.5 mm | 0.0% | 0.0% | foot_lead_mm, foot_occupancy_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| per_long | -9.9 mm | -12.3 mm | 64.5% | 64.5% | foot_lead_mm, foot_occupancy_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| per_tert | +17.6 mm | -6.7 mm | 64.5% | 77.4% | foot_occupancy_mm, hardware_gap_mm, no_force_poses |
| psoas | -21.3 mm | -32.8 mm | 19.4% | 100.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| rect_fem | -17.2 mm | -34.4 mm | 0.0% | 0.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| sar | -26.2 mm | -46.6 mm | 90.3% | 90.3% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| semimem | -25.6 mm | -42.3 mm | 87.1% | 87.1% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| soleus | -16.2 mm | -29.2 mm | 0.0% | 64.5% | sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| tfl | -29.4 mm | -46.7 mm | 22.6% | 100.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| tib_ant | +18.0 mm | +1.1 mm | 25.8% | 35.5% | cable_gap_mm, no_force_poses |
| tib_post | -24.8 mm | -28.5 mm | 0.0% | 0.0% | foot_lead_mm, foot_occupancy_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| vas_int | -25.4 mm | -47.2 mm | 0.0% | 25.8% | bone_mm, tendon_span_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |

Positive gaps reported at 18 mm are lower bounds. Pair CSV pose indices are zero-based into `dense/poses.json`.

## Compliant

Groups clearing the modeled checks: ercspn, intobl.

Groups with no inflated sleeve overlap: ercspn, ext_dig, ext_hal, flex_dig, intobl, per_brev, per_tert, rect_fem, tib_ant.

| Group | Min. sleeve gap | Min. hardware gap | Torque target met | Active force | Failed checks |
|---|---:|---:|---:|---:|---|
| add_mag3 | -20.9 mm | -36.6 mm | 0.0% | 87.1% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| bifemlh | -30.6 mm | -45.0 mm | 0.0% | 100.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| bifemsh | -24.2 mm | -23.1 mm | 19.4% | 100.0% | sleeve_gap_mm, hardware_gap_mm, cable_gap_mm |
| ercspn | +18.0 mm | +18.0 mm | 0.0% | 100.0% | no_force_poses |
| ext_dig | +2.0 mm | -22.6 mm | 100.0% | 100.0% | tendon_span_mm, foot_occupancy_mm, hardware_gap_mm |
| ext_hal | +15.2 mm | -16.7 mm | 93.5% | 100.0% | hardware_gap_mm, cable_gap_mm, no_force_poses |
| extobl | -22.8 mm | -25.1 mm | 0.0% | 100.0% | sleeve_gap_mm, hardware_gap_mm, no_force_poses |
| flex_dig | +18.0 mm | -17.5 mm | 100.0% | 100.0% | foot_lead_mm, foot_occupancy_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| flex_hal | -5.6 mm | -32.0 mm | 61.3% | 100.0% | foot_lead_mm, foot_occupancy_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| glut_max3 | -7.2 mm | -34.1 mm | 9.7% | 83.9% | sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| grac | -22.9 mm | -49.0 mm | 100.0% | 100.0% | sleeve_gap_mm, hardware_gap_mm, cable_gap_mm |
| iliacus | -24.5 mm | -45.4 mm | 25.8% | 80.6% | sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| intobl | +18.0 mm | +14.3 mm | 0.0% | 100.0% | no_force_poses |
| lat_gas | -35.1 mm | -44.0 mm | 0.0% | 0.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| med_gas | -35.1 mm | -48.2 mm | 0.0% | 0.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| per_brev | +10.7 mm | -26.8 mm | 61.3% | 100.0% | foot_lead_mm, foot_occupancy_mm, hardware_gap_mm, cable_gap_mm |
| per_long | -24.2 mm | -43.2 mm | 100.0% | 100.0% | foot_lead_mm, foot_occupancy_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm |
| per_tert | +18.0 mm | -8.8 mm | 32.3% | 90.3% | foot_occupancy_mm, hardware_gap_mm, no_force_poses |
| psoas | -24.5 mm | -47.5 mm | 71.0% | 93.5% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| rect_fem | +1.0 mm | -27.6 mm | 0.0% | 0.0% | bone_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| sar | -16.7 mm | -38.8 mm | 87.1% | 100.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| semimem | -25.4 mm | -48.2 mm | 0.0% | 100.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| soleus | -9.7 mm | -37.1 mm | 0.0% | 100.0% | foot_occupancy_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| tfl | -8.8 mm | -28.6 mm | 54.8% | 100.0% | bone_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm, no_force_poses |
| tib_ant | +18.0 mm | -41.7 mm | 67.7% | 100.0% | hardware_gap_mm, cable_gap_mm |
| tib_post | -8.7 mm | -29.5 mm | 80.6% | 100.0% | foot_lead_mm, home_side_mm, foot_occupancy_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm |
| vas_int | -24.2 mm | -49.0 mm | 3.2% | 100.0% | bone_mm, tendon_span_mm, sleeve_gap_mm, hardware_gap_mm, cable_gap_mm |

Positive gaps reported at 18 mm are lower bounds. Pair CSV pose indices are zero-based into `dense/poses.json`.
