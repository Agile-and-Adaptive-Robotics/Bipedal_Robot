# Coordinated ankle assembly

All 17 nominal 20 mm BPAs were modeled with independent tendons and brackets. The selected layout was checked at 343 simultaneous ankle, subtalar, and MTP poses.

Rigid conflicts changed from 47 to 10 actuator pairs. Local route failures changed from 15 to 12. Mean capped signed torque coverage changed from 70.0% to 82.4%.

| Group | Ankle target met before → after | Second target before → after | No force before → after |
|---|---:|---:|---:|
| soleus | 0.0% → 0.0% | — | 16.3% → 12.2% |
| tib_post | 85.7% → 83.7% | 85.7% → 77.6% | 0.0% → 0.0% |
| tib_ant | 0.0% → 67.3% | 55.1% → 98.0% | 0.0% → 0.0% |
| per_brev | 6.1% → 22.4% | 0.0% → 59.2% | 0.0% → 0.0% |
| per_long | 42.9% → 81.6% | 10.2% → 98.0% | 0.0% → 0.0% |
| per_tert | 24.5% → 22.4% | 59.2% → 79.6% | 0.0% → 0.0% |
| flex_dig | 91.0% → 85.7% | 92.1% → 85.7% | 7.9% → 14.3% |
| flex_hal | 30.6% → 92.1% | 32.7% → 56.6% | 18.1% → 2.9% |
| ext_hal | 55.7% → 55.7% | 75.8% → 75.8% | 9.0% → 9.0% |
| ext_dig | 90.7% → 92.7% | 93.6% → 93.3% | 0.0% → 0.0% |

## Remaining modeled rigid conflicts

| Actuator A | Actuator B | Margin |
|---|---|---:|
| per_brev 2 | per_long 3 | -12.42 mm |
| tib_post 1 | per_brev 2 | -9.13 mm |
| tib_post 2 | flex_hal 2 | -6.30 mm |
| per_brev 2 | flex_hal 2 | -5.98 mm |
| per_tert 1 | ext_hal 1 | -3.15 mm |
| ext_dig 1 | ext_dig 2 | -2.88 mm |
| tib_ant 2 | per_long 1 | -2.07 mm |
| ext_hal 1 | ext_dig 2 | -1.47 mm |
| soleus 1 | flex_hal 2 | -1.00 mm |
| per_long 1 | per_long 2 | -0.65 mm |

## Individual route blockers

| Actuator | Tibia margin | Tendon lead margin | Blockers |
|---|---:|---:|---|
| soleus 1 | +46.52 mm | +7.15 mm | no-force poses |
| tib_post 1 | -0.72 mm | +0.26 mm | shaft lead, tibia |
| tib_post 2 | +63.43 mm | -4.25 mm | tibial lead |
| tib_ant 1 | +35.16 mm | +1.24 mm | pass |
| tib_ant 2 | +16.30 mm | +29.27 mm | pass |
| per_brev 1 | +29.73 mm | -2.87 mm | tibial lead |
| per_brev 2 | +31.80 mm | -3.26 mm | tibial lead |
| per_long 1 | +13.20 mm | -1.15 mm | tibial lead |
| per_long 2 | +65.76 mm | -0.01 mm | pass |
| per_long 3 | +53.19 mm | +2.42 mm | pass |
| per_tert 1 | +23.35 mm | +15.29 mm | pass |
| flex_dig 1 | +5.39 mm | -2.50 mm | no-force poses, tibial lead |
| flex_hal 1 | +31.59 mm | +1.59 mm | no-force poses |
| flex_hal 2 | +20.86 mm | -1.80 mm | no-force poses, tendon length, tibial lead |
| ext_hal 1 | +0.68 mm | +1.72 mm | no-force poses, shaft lead |
| ext_dig 1 | +33.48 mm | +7.01 mm | tendon length |
| ext_dig 2 | +33.39 mm | +8.55 mm | tendon length |

The before–after comparison uses the preceding 20 mm ankle assembly on the same pose grid. The dissertation’s 2019 comparison is a separate 27-site, area-weighted capability study. The visuals show solved vessel envelopes and provisional fitting, stop, and tackle envelopes. The preview is a routing model, with CAD bracket structure and physical reeving still to be verified.
