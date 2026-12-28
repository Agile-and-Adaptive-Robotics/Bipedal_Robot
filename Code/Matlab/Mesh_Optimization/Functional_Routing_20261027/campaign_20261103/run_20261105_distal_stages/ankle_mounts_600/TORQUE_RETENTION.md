# Signed torque retained

Coverage is the sum of delivered torque in the target direction, capped at the human target at each pose, divided by the sum of human target magnitudes. Slack, stroke failure, and wrong-direction torque contribute zero.

| Group | Branch | Ankle coverage | Second-joint coverage | Local constraints |
|---|---|---:|---:|---|
| ext_dig | rigid | 30% → 25% | 27% → 34% | pass |
| ext_hal | rigid | 30% → 38% | 74% → 98% | pass |
| flex_dig | rigid | 0% → 71% | 55% → 59% | pass |
| flex_hal | rigid | 10% → 57% | 30% → 41% | pass |
| per_brev | rigid | 30% → 81% | 48% → 70% | fail |
| per_long | rigid | 4% → 32% | 6% → 5% | pass |
| per_tert | rigid | 53% → 49% | 56% → 88% | pass |
| tib_ant | rigid | 7% → 2% | 7% → 23% | pass |
| tib_post | rigid | 45% → 91% | 89% → 87% | fail |
| ext_dig | compliant | 81% → 94% | 89% → 98% | pass |
| ext_hal | compliant | 33% → 38% | 97% → 97% | pass |
| flex_dig | compliant | 39% → 83% | 42% → 66% | pass |
| flex_hal | compliant | 1% → 31% | 7% → 26% | pass |
| per_brev | compliant | 9% → 50% | 14% → 14% | fail |
| per_long | compliant | 6% → 37% | 9% → 6% | pass |
| per_tert | compliant | 86% → 79% | 88% → 100% | fail |
| tib_ant | compliant | 7% → 6% | 8% → 26% | pass |
| tib_post | compliant | 20% → 84% | 61% → 74% | fail |
