# Coupled ankle stage

Each non-soleus row uses one BiPulley equilibrium per ankle × second-coordinate pose. The human targets were recomputed on matching poses. Soleus uses an ankle-only sweep. Geometry checks are local and gains above 1× are ideal topology screens.

| Group | Branch | Gain | Ankle met | Second coordinate met | Both met | Bad transmission cells | Local constraints | Seed both met |
|---|---|---:|---:|---:|---:|---:|---|---:|
| ext_dig | rigid | 1× | 15/121 | 0/121 | 0/121 | 0/121 | fail | 0/121 |
| ext_hal | rigid | 1× | 0/121 | 57/121 | 0/121 | 14/121 | fail | 20/121 |
| flex_dig | rigid | 1× | 0/121 | 2/121 | 0/121 | 0/121 | fail | 0/121 |
| flex_hal | rigid | 1× | 0/121 | 14/121 | 0/121 | 12/121 | fail | 6/121 |
| per_brev | rigid | 2× | 0/121 | 9/121 | 0/121 | 0/121 | fail | 0/121 |
| per_long | rigid | 2× | 0/121 | 0/121 | 0/121 | 0/121 | fail | 0/121 |
| per_tert | rigid | 3× | 26/121 | 26/121 | 26/121 | 5/121 | fail | 0/121 |
| tib_ant | rigid | 3× | 0/121 | 0/121 | 0/121 | 0/121 | pass | 0/121 |
| tib_post | rigid | 1× | 10/121 | 70/121 | 9/121 | 0/121 | fail | 9/121 |
| ext_dig | compliant | 1× | 73/121 | 73/121 | 64/121 | 0/121 | fail | 6/121 |
| ext_hal | compliant | 1× | 3/121 | 107/121 | 2/121 | 0/121 | fail | 0/121 |
| flex_dig | compliant | 1× | 1/121 | 1/121 | 1/121 | 0/121 | pass | 1/121 |
| flex_hal | compliant | 3× | 0/121 | 0/121 | 0/121 | 0/121 | fail | 3/121 |
| per_brev | compliant | 2× | 0/121 | 0/121 | 0/121 | 0/121 | fail | 0/121 |
| per_long | compliant | 2× | 1/121 | 0/121 | 0/121 | 0/121 | fail | 0/121 |
| per_tert | compliant | 3× | 65/121 | 66/121 | 64/121 | 0/121 | fail | 0/121 |
| tib_ant | compliant | 3× | 0/121 | 0/121 | 0/121 | 0/121 | pass | 0/121 |
| tib_post | compliant | 1× | 8/121 | 23/121 | 7/121 | 0/121 | fail | 9/121 |
