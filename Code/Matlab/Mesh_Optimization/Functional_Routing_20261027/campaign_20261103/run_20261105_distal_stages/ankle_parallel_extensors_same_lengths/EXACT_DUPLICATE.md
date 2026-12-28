# Exact duplicate of the saved ankle extensor routes

The EDL test changed the actuator count from one to two nominal 20 mm BPAs. Both lengths remained 186.00 mm BPA rest and 257.01 mm tendon. The EHL test changed the count from one to two nominal 10 mm BPAs and kept 165.58 mm BPA rest and 273.29 mm tendon. The route points remained fixed, and both groups had zero tackle sheaves.

| Group and load path | Ankle signed target met | MTP signed target met | Sampled range with no force |
|---|---:|---:|---:|
| EDL, one BPA | 79.8% | 90.0% | 0.0% |
| EDL, two BPAs on one shared compliant insertion | 0.0% | 0.0% | 100.0% |
| EDL, sum of two independent unchanged load paths | 94.3% | 100.0% | 0.0% |
| EHL, one BPA | 8.4% | 87.5% | 0.0% |
| EHL, two BPAs on one shared compliant insertion | 14.7% | 62.6% | 35.4% |
| EHL, sum of two independent unchanged load paths | 33.8% | 95.2% | 0.0% |

The independent reference sums the two original force and torque solutions at each of the 441 poses. It assumes each replica has its own unchanged load path and supports. It is a torque reference before physically spacing and verifying two independent routes.

The shared-insertion no-force region consists of slack poses. At −1° ankle and 0° MTP, the EDL insertion-displacement term at zero contraction doubles from 28.18 mm to 56.36 mm. The equilibrium residual starts at −21.07 mm with one BPA and +6.95 mm with two BPAs. A contraction sweep found no interior root for the slack cells. Disabling only the insertion compliance as a diagnostic recovered zero slack and gave 487 N with one BPA and 972 N with two at the same pose. This isolates the effect in the shared compliant model. The fitted insertion stiffness has not been validated for a shared two-BPA assembly.

The shared layout had −8.68 mm EDL and −2.14 mm EHL tibial margins, and −17.45 mm clearance between the groups’ fittings at the tested spacings. None of the unchanged-geometry trials was selected as a replacement.
