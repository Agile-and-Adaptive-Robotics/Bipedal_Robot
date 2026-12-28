# Signed torque retained

Coverage is the sum of delivered torque in the target direction, capped at the human target at each pose, divided by the sum of human target magnitudes. Slack, stroke failure, and wrong-direction torque contribute zero.

| Group | Branch | Ankle coverage | Second-joint coverage | Local constraints |
|---|---|---:|---:|---|
| ext_dig | compliant | 92% → 0% | 99% → 0% | fail |
| ext_hal | compliant | 37% → 43% | 98% → 71% | fail |
