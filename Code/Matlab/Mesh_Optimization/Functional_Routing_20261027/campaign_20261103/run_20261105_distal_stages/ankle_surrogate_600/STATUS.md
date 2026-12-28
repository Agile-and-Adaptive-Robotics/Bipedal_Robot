# Distal routing stage

Isolated candidates. The recheck uses 31 poses per existing sweep and resampled human targets. Route views show centerlines at the OpenSim default pose. Gains above 1× are ideal reeving screens. Local clearance does not establish assembled packaging.

| Group | Branch | Length fit | Gain | Signed target poses met | Local constraint failures |
|---|---|---|---:|---:|---|
| ext_dig | compliant | yes | 1× | 0.0% | bone_exclusion |
| ext_dig | rigid | yes | 1× | 0.0% | span_foot_pass2, tx_infeasible_cells, invalid_torque_cells, physical_foot_occupancy, bone_exclusion |
| ext_hal | compliant | yes | 1× | 0.0% | bone_exclusion |
| ext_hal | rigid | no | 1× | 0.0% | tx_infeasible_cells, invalid_torque_cells, bone_exclusion |
| flex_dig | compliant | yes | 1× | 0.0% | none |
| flex_dig | rigid | yes | 1× | 0.0% | span_foot_pass2, tx_infeasible_cells, invalid_torque_cells, tibial_lead_clearance |
| flex_hal | compliant | yes | 3× | 0.0% | tx_infeasible_cells, invalid_torque_cells, bone_exclusion |
| flex_hal | rigid | no | 1× | 0.0% | span_foot_pass2, tx_infeasible_cells, invalid_torque_cells, bone_exclusion |
| per_brev | compliant | yes | 2× | 0.0% | tx_infeasible_cells, bone_exclusion, tibial_lead_clearance |
| per_brev | rigid | yes | 2× | 9.7% | span_foot_pass1, tx_infeasible_cells, bone_exclusion, tibial_lead_clearance |
| per_long | compliant | yes | 2× | 0.0% | bone_exclusion |
| per_long | rigid | yes | 2× | 0.0% | bone_exclusion |
| per_tert | compliant | yes | 3× | 0.0% | tx_infeasible_cells, invalid_torque_cells, within_group_bpa_overlap, bone_exclusion, tibial_lead_clearance |
| per_tert | rigid | no | 3× | 0.0% | span_foot_pass2, tx_infeasible_cells, invalid_torque_cells, bone_exclusion, tibial_lead_clearance |
| soleus | compliant | no | 1× | 0.0% | span_foot_pass1, tx_slack_cells, bone_exclusion, tibial_lead_clearance |
| soleus | rigid | no | 1× | 0.0% | span_foot_pass1, tx_slack_cells, within_group_bpa_overlap, bone_exclusion, tibial_lead_clearance |
| tib_ant | compliant | yes | 3× | 0.0% | none |
| tib_ant | rigid | yes | 3× | 0.0% | none |
| tib_post | compliant | yes | 1× | 6.5% | none |
| tib_post | rigid | yes | 1× | 61.3% | none |

## Surrogate searches

| Group | Branch | Evaluations | Seed objective | Final objective |
|---|---|---:|---:|---:|
| ext_dig | compliant | 600 | 89862 | 1605.9 |
| ext_dig | rigid | 600 | 54626 | 7086.3 |
| ext_hal | compliant | 600 | 96043 | 2390 |
| ext_hal | rigid | 600 | 68194 | 20124 |
| flex_dig | compliant | 600 | 192.31 | 191.22 |
| flex_dig | rigid | 600 | 56494 | 2601.8 |
| flex_hal | compliant | 600 | 59368 | 465.76 |
| flex_hal | rigid | 600 | 57889 | 13559 |
| per_brev | compliant | 600 | 7466.2 | 1167 |
| per_brev | rigid | 600 | 3180.3 | 2857.1 |
| per_long | compliant | 600 | 1561.9 | 1285.6 |
| per_long | rigid | 600 | 1777.8 | 607.84 |
| per_tert | compliant | 600 | 1.0622e+05 | 4919.8 |
| per_tert | rigid | 600 | 1.0169e+05 | 11498 |
| soleus | compliant | 600 | 12675 | 12662 |
| soleus | rigid | 600 | 12607 | 12589 |
| tib_ant | compliant | 600 | 265.58 | 265.52 |
| tib_ant | rigid | 600 | 267.38 | 266.28 |
| tib_post | compliant | 600 | 699.54 | 686.39 |
| tib_post | rigid | 600 | 630.84 | 619.39 |
