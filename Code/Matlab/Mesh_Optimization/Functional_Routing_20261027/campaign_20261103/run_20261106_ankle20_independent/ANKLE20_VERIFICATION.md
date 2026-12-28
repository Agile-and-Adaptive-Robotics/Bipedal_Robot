# Tibia-down 20 mm routing verification

Each group and branch screened independent 20 mm BPAs. Identical load paths share the geometry calculation and sum their wrenches. The general packaging screen spaces the vessels about the representative route. The fixed-length EDL trial solves and exports two distinct tendons and mount positions.

The EDL rows in the table refer to the general optimization search. The separately routed pair used in the compliant assembly and its OpenSim preview met 94.8% of the ankle and 97.3% of the MTP targets, with force throughout the sampled range. See the fixed-length pair verification for its clearances and exact geometry.

The table uses 21 × 21 coupled poses, with a 31-point ankle-only check for soleus. Sheave counts above zero describe ideal topologies.

| Group | Branch | BPAs | Sheaves | Ankle met | Second joint met | No force | Bone (mm) | Local screen |
|---|---|---:|---:|---:|---:|---:|---:|---|
| ext_dig | compliant | 1 | 0 | 68.7% | MTP 66.0% | 0.0% | 0.36 | EHL layer |
| ext_dig | rigid | 1 | 0 | 46.3% | MTP 79.6% | 0.0% | 2.77 | EHL layer |
| ext_hal | compliant | 1 | 0 | 84.8% | MTP 95.2% | 0.0% | 3.62 | pass |
| ext_hal | rigid | 1 | 0 | 92.3% | MTP 100.0% | 0.0% | 1.71 | pass |
| flex_dig | compliant | 1 | 0 | 100.0% | MTP 100.0% | 0.0% | 1.04 | pass |
| flex_dig | rigid | 1 | 0 | 98.0% | MTP 100.0% | 0.0% | 7.88 | pass |
| flex_hal | compliant | 2 | 4 | 44.2% | MTP 42.4% | 0.0% | 1.58 | pass |
| flex_hal | rigid | 1 | 0 | 100.0% | MTP 67.3% | 0.0% | 2.61 | pass |
| per_brev | compliant | 2 | 2 | 1.4% | subtalar 79.8% | 0.0% | 2.04 | tibial tendon lead |
| per_brev | rigid | 1 | 1 | 39.5% | subtalar 27.0% | 0.0% | -0.07 | tibial tendon lead |
| per_long | compliant | 3 | 3 | 78.7% | subtalar 4.5% | 0.0% | 0.82 | pass |
| per_long | rigid | 2 | 2 | 79.1% | subtalar 4.3% | 0.0% | 0.21 | pass |
| per_tert | compliant | 1 | 2 | 23.8% | subtalar 55.3% | 0.0% | 0.22 | pass |
| per_tert | rigid | 1 | 2 | 12.0% | subtalar 68.3% | 0.0% | -0.05 | pass |
| soleus | compliant | 1 | 0 | 0.0% | — | 0.0% | -13.16 | bone_exclusion, tibial_lead_clearance |
| soleus | rigid | 2 | 0 | 0.0% | — | 0.0% | -6.05 | bone_exclusion |
| tib_ant | compliant | 2 | 4 | 0.0% | subtalar 71.7% | 0.0% | 0.82 | pass |
| tib_ant | rigid | 2 | 4 | 0.0% | subtalar 83.4% | 0.0% | 0.80 | pass |
| tib_post | compliant | 2 | 0 | 93.0% | subtalar 90.5% | 0.0% | 0.88 | tibial tendon lead |
| tib_post | rigid | 3 | 0 | 86.4% | subtalar 84.4% | 0.0% | 1.53 | tibial tendon lead |

## Simultaneous rigid hardware check

The compliant assembly uses the separately routed fixed-length EDL pair.

- Rigid has 21 of 45 group pairs below the rigid hardware requirement. The smallest margin is -50.81 mm between tib_ant and ext_hal.
- Compliant has 25 of 45 group pairs below the rigid hardware requirement. The smallest margin is -51.35 mm between tib_ant and ext_hal.
