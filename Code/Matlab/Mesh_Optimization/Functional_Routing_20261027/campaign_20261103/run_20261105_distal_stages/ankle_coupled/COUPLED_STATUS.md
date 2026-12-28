# Coupled ankle stage

Each non-soleus row uses one BiPulley equilibrium per ankle × second-coordinate pose. The human targets were recomputed on matching poses. Soleus uses an ankle-only sweep. Geometry checks are local and gains above 1× are ideal topology screens.

| Group | Branch | Gain | Ankle met | Second coordinate met | Both met | Bad transmission cells | Local constraints |
|---|---|---:|---:|---:|---:|---:|---|
| ext_dig | rigid | 1× | 0/121 | 0/121 | 0/121 | 70/121 | fail |
| ext_hal | rigid | 1× | 23/121 | 28/121 | 20/121 | 73/121 | fail |
| flex_dig | rigid | 1× | 0/121 | 0/121 | 0/121 | 71/121 | fail |
| flex_hal | rigid | 1× | 6/121 | 32/121 | 6/121 | 61/121 | fail |
| per_brev | rigid | 2× | 0/121 | 17/121 | 0/121 | 0/121 | fail |
| per_long | rigid | 2× | 0/121 | 0/121 | 0/121 | 0/121 | fail |
| per_tert | rigid | 3× | 0/121 | 0/121 | 0/121 | 121/121 | fail |
| tib_ant | rigid | 3× | 0/121 | 0/121 | 0/121 | 0/121 | pass |
| tib_post | rigid | 1× | 10/121 | 58/121 | 9/121 | 0/121 | fail |
| ext_dig | compliant | 1× | 6/121 | 6/121 | 6/121 | 115/121 | fail |
| ext_hal | compliant | 1× | 0/121 | 3/121 | 0/121 | 118/121 | fail |
| flex_dig | compliant | 1× | 1/121 | 1/121 | 1/121 | 0/121 | pass |
| flex_hal | compliant | 3× | 3/121 | 20/121 | 3/121 | 60/121 | fail |
| per_brev | compliant | 2× | 0/121 | 0/121 | 0/121 | 4/121 | fail |
| per_long | compliant | 2× | 1/121 | 0/121 | 0/121 | 0/121 | fail |
| per_tert | compliant | 3× | 0/121 | 0/121 | 0/121 | 121/121 | fail |
| tib_ant | compliant | 3× | 0/121 | 0/121 | 0/121 | 0/121 | pass |
| tib_post | compliant | 1× | 10/121 | 22/121 | 9/121 | 0/121 | fail |
