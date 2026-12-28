# Coordinated ankle assembly

All 17 nominal 20 mm BPAs were modeled with independent tendons and brackets. The selected layout was checked at 343 simultaneous ankle, subtalar, and MTP poses.

Rigid conflicts changed from 47 to 3 actuator pairs. Local route failures changed from 15 to 12. Mean capped signed torque coverage changed from 70.0% to 83.3%. Mean active-force coverage changed from 94.9% to 96.2%. The largest modeled vessel overlap is 0.00 mm.

| Group | Ankle target met before → after | Second target before → after | No force before → after |
|---|---:|---:|---:|
| soleus | 0.0% → 0.0% | — | 16.3% → 12.2% |
| tib_post | 85.7% → 81.6% | 85.7% → 77.6% | 0.0% → 0.0% |
| tib_ant | 0.0% → 67.3% | 55.1% → 100.0% | 0.0% → 0.0% |
| per_brev | 6.1% → 32.7% | 0.0% → 53.1% | 0.0% → 0.0% |
| per_long | 42.9% → 81.6% | 10.2% → 98.0% | 0.0% → 0.0% |
| per_tert | 24.5% → 26.5% | 59.2% → 85.7% | 0.0% → 0.0% |
| flex_dig | 91.0% → 85.7% | 92.1% → 85.7% | 7.9% → 14.3% |
| flex_hal | 30.6% → 93.0% | 32.7% → 56.6% | 18.1% → 2.9% |
| ext_hal | 55.7% → 55.7% | 75.8% → 75.8% | 9.0% → 9.0% |
| ext_dig | 90.7% → 93.0% | 93.6% → 94.5% | 0.0% → 0.0% |

## Remaining modeled rigid conflicts

| Actuator A | Actuator B | Margin |
|---|---|---:|
| tib_post 2 | flex_hal 2 | -6.30 mm |
| per_brev 2 | per_long 3 | -3.22 mm |
| per_long 1 | per_long 2 | -0.65 mm |

## Individual route blockers

| Actuator | Tibia margin | Tendon lead margin | Blockers |
|---|---:|---:|---|
| soleus 1 | +47.90 mm | +7.75 mm | no-force poses |
| tib_post 1 | -0.72 mm | +0.26 mm | shaft lead, tibia |
| tib_post 2 | +71.31 mm | -4.26 mm | tibial lead |
| tib_ant 1 | +35.16 mm | +1.24 mm | pass |
| tib_ant 2 | +27.29 mm | +31.29 mm | pass |
| per_brev 1 | +29.73 mm | -2.87 mm | tibial lead |
| per_brev 2 | +43.96 mm | -3.32 mm | tibial lead |
| per_long 1 | +13.20 mm | -1.15 mm | tibial lead |
| per_long 2 | +53.92 mm | -0.06 mm | pass |
| per_long 3 | +61.86 mm | +2.39 mm | pass |
| per_tert 1 | +34.15 mm | +16.08 mm | pass |
| flex_dig 1 | +5.39 mm | -2.50 mm | no-force poses, tibial lead |
| flex_hal 1 | +31.59 mm | +1.59 mm | no-force poses |
| flex_hal 2 | +22.08 mm | -1.88 mm | no-force poses, tendon length, tibial lead |
| ext_hal 1 | +0.68 mm | +1.72 mm | no-force poses, shaft lead |
| ext_dig 1 | +33.48 mm | +7.01 mm | tendon length |
| ext_dig 2 | +34.19 mm | +8.57 mm | tendon length |

The before–after comparison uses the preceding 20 mm ankle assembly on the same pose grid. The dissertation’s 2019 comparison is a separate 27-site, area-weighted capability study. The visuals show solved vessel envelopes and provisional fitting, stop, and tackle envelopes. Dotted reach lines indicate candidate mount supports. The preview is a routing model, with CAD bracket structure and physical reeving still to be verified.
