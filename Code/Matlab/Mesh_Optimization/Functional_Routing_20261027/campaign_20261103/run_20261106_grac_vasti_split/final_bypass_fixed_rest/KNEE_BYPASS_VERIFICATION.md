# Gracilis bypass and three vasti groups

The three vasti groups each use two nominal 20 mm BPAs in shaft-aligned rows. Each channel has an independent tendon and brackets. The cam uses the recorded contact samples and a reduced-order tendon closure. The gracilis verification uses BiPulley for tension and virtual work on the guided cable path for signed torque. The shank attachment points are the original packed gracilis points.

The pair clearance table checks the inflated sleeves, cable centerlines with a 1 mm radius, end fittings, guides, and the original 63.5 mm tackle-envelope assumption plus 2 mm radial allowance. This tackle size is a packaging proxy. The 38.1 mm alternate is a footprint sensitivity check with the same allowance. Hardware placement, tangent geometry, and load ratings still need part-level verification.

OpenSim overlays were reopened to check native frames. The cam path points in those overlays are the home-pose preview. The saved MATLAB and JSON data carry the changing contact geometry.

| Branch | Group | Hip target met | Knee target met | No force |
|---|---|---:|---:|---:|
| rigid | Vastus medialis | — | 48.9% | 0.0% |
| rigid | Vastus intermedius | — | 40.2% | 0.0% |
| rigid | Vastus lateralis | — | 29.3% | 0.0% |
| rigid | Gracilis | 100.0% | 13.6% | 0.0% |
| compliant | Vastus medialis | — | 47.8% | 0.0% |
| compliant | Vastus intermedius | — | 45.7% | 0.0% |
| compliant | Vastus lateralis | — | 32.6% | 0.0% |
| compliant | Gracilis | 100.0% | 15.4% | 0.0% |
