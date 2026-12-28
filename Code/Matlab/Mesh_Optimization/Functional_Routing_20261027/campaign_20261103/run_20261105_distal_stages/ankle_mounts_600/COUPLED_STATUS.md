# Coupled ankle stage

Each non-soleus row uses one BiPulley equilibrium per ankle × second-coordinate pose. The human targets were recomputed on matching poses. Soleus uses an ankle-only sweep. Geometry checks are local and gains above 1× are ideal topology screens.

| Group | Branch | Gain | Ankle met | Second coordinate met | Both met | Sampled RoM with no force | Local constraints | Seed both met |
|---|---|---:|---:|---:|---:|---:|---|---:|
| ext_dig | rigid | 1× | 0.0% | 0.0% | 0.0% | 0.0% | pass | 0.0% |
| ext_hal | rigid | 1× | 0.0% | 87.6% | 0.0% | 0.0% | pass | 0.0% |
| flex_dig | rigid | 1× | 13.2% | 5.0% | 5.0% | 0.0% | pass | 0.0% |
| flex_hal | rigid | 1× | 14.0% | 30.6% | 9.1% | 0.0% | pass | 0.0% |
| per_brev | rigid | 2× | 39.7% | 28.9% | 25.6% | 0.0% | fail | 0.0% |
| per_long | rigid | 2× | 2.5% | 0.0% | 0.0% | 0.0% | pass | 0.0% |
| per_tert | rigid | 3× | 11.6% | 66.1% | 11.6% | 0.0% | pass | 21.5% |
| tib_ant | rigid | 3× | 0.0% | 0.0% | 0.0% | 0.0% | pass | 0.0% |
| tib_post | rigid | 1× | 57.0% | 51.2% | 37.2% | 0.0% | fail | 7.4% |
| ext_dig | compliant | 1× | 69.4% | 86.8% | 61.2% | 0.0% | pass | 52.9% |
| ext_hal | compliant | 1× | 9.1% | 86.0% | 7.4% | 0.0% | pass | 1.7% |
| flex_dig | compliant | 1× | 28.1% | 7.4% | 7.4% | 0.0% | pass | 0.8% |
| flex_hal | compliant | 3× | 7.4% | 15.7% | 6.6% | 0.0% | pass | 0.0% |
| per_brev | compliant | 2× | 14.0% | 0.8% | 0.0% | 0.0% | fail | 0.0% |
| per_long | compliant | 2× | 3.3% | 0.0% | 0.0% | 0.0% | pass | 0.0% |
| per_tert | compliant | 3× | 43.0% | 97.5% | 43.0% | 0.0% | fail | 52.9% |
| tib_ant | compliant | 3× | 0.0% | 0.0% | 0.0% | 0.0% | pass | 0.0% |
| tib_post | compliant | 1× | 36.4% | 34.7% | 21.5% | 0.0% | fail | 5.8% |
