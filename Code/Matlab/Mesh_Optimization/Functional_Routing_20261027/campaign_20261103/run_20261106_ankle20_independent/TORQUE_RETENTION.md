# Signed torque retained

Coverage is the sum of delivered torque in the target direction, capped at the human target at each pose, divided by the sum of human target magnitudes. Slack, stroke failure, and wrong-direction torque contribute zero.

| Group | Branch | Ankle coverage | Second-joint coverage | Local constraints |
|---|---|---:|---:|---|
| ext_dig | rigid | 78% | 97% | fail |
| ext_hal | rigid | 99% | 100% | pass |
| flex_dig | rigid | 100% | 100% | pass |
| flex_hal | rigid | 100% | 66% | pass |
| per_brev | rigid | 82% | 69% | fail |
| per_long | rigid | 94% | 67% | pass |
| per_tert | rigid | 51% | 90% | pass |
| tib_ant | rigid | 36% | 96% | pass |
| tib_post | rigid | 97% | 98% | fail |
| ext_dig | compliant | 90% | 95% | fail |
| ext_hal | compliant | 97% | 98% | pass |
| flex_dig | compliant | 100% | 100% | pass |
| flex_hal | compliant | 82% | 49% | pass |
| per_brev | compliant | 34% | 96% | fail |
| per_long | compliant | 96% | 70% | pass |
| per_tert | compliant | 57% | 83% | pass |
| tib_ant | compliant | 52% | 94% | pass |
| tib_post | compliant | 99% | 99% | fail |
