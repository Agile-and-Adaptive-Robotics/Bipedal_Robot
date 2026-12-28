# Coupled ankle stage

Each non-soleus row uses one BiPulley equilibrium per ankle × second-coordinate pose. The human targets were recomputed on matching poses. Soleus uses an ankle-only sweep. Geometry checks are local and gains above 1× are ideal topology screens.

| Group | Branch | Gain | Ankle met | Second coordinate met | Both met | Sampled RoM with no force | Local constraints | Seed both met |
|---|---|---:|---:|---:|---:|---:|---|---:|
| ext_dig | rigid | 1× | 0.0% | 0.0% | 0.0% | 0.0% | fail | 0.0% |
| ext_dig | compliant | 1× | 76.9% | 86.8% | 65.3% | 0.0% | pass | 43.8% |
