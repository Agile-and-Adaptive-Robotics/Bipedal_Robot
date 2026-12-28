# Coupled ankle stage

Each non-soleus row uses one BiPulley equilibrium per ankle × second-coordinate pose. The human targets were recomputed on matching poses. Soleus uses an ankle-only sweep. Geometry checks are local and gains above 1× are ideal topology screens.

| Group | Branch | Gain | Ankle met | Second coordinate met | Sampled RoM with no force | Local constraints |
|---|---|---:|---:|---:|---:|---|
| ext_dig | rigid | 1× | 46.3% | 79.6% | 0.0% | fail |
| ext_hal | rigid | 1× | 92.3% | 100.0% | 0.0% | pass |
| flex_dig | rigid | 1× | 98.0% | 100.0% | 0.0% | pass |
| flex_hal | rigid | 1× | 100.0% | 67.3% | 0.0% | pass |
| per_brev | rigid | 2× | 39.5% | 27.0% | 0.0% | fail |
| per_long | rigid | 2× | 79.1% | 4.3% | 0.0% | pass |
| per_tert | rigid | 3× | 12.0% | 68.3% | 0.0% | pass |
| tib_ant | rigid | 3× | 0.0% | 83.4% | 0.0% | pass |
| tib_post | rigid | 1× | 86.4% | 84.4% | 0.0% | fail |
| ext_dig | compliant | 1× | 68.7% | 66.0% | 0.0% | fail |
| ext_hal | compliant | 1× | 84.8% | 95.2% | 0.0% | pass |
| flex_dig | compliant | 1× | 100.0% | 100.0% | 0.0% | pass |
| flex_hal | compliant | 3× | 44.2% | 42.4% | 0.0% | pass |
| per_brev | compliant | 2× | 1.4% | 79.8% | 0.0% | fail |
| per_long | compliant | 2× | 78.7% | 4.5% | 0.0% | pass |
| per_tert | compliant | 3× | 23.8% | 55.3% | 0.0% | pass |
| tib_ant | compliant | 3× | 0.0% | 71.7% | 0.0% | pass |
| tib_post | compliant | 1× | 93.0% | 90.5% | 0.0% | fail |
