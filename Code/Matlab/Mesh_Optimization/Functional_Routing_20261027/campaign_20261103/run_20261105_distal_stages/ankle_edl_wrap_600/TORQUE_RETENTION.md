# Signed torque retained

Coverage is the sum of delivered torque in the target direction, capped at the human target at each pose, divided by the sum of human target magnitudes. Slack, stroke failure, and wrong-direction torque contribute zero.

| Group | Branch | Ankle coverage | Second-joint coverage | Local constraints |
|---|---|---:|---:|---|
| ext_dig | rigid | 25% → 17% | 34% → 33% | fail |
| ext_dig | compliant | 94% → 79% | 98% → 98% | fail |
