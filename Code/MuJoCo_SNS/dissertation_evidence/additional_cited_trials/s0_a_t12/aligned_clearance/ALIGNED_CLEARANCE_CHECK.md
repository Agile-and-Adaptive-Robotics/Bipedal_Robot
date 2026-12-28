# Independent aligned clearance/load check

Source: `D:\temp\biw2lvar_ground_20261208\spring0\s0_a_t12\aligned_trace.npz`

Stage: 4; applicable supported-ground protocol: True.

Independent combined gate: **True**. Clearance gate: True; once-counted contact gate: True; knee gate: True; timing gate: True.

Qualified swings R/L: 5/4.

All actual talus/calcaneus/toes mesh vertices are evaluated at every saved 2 ms state using the exact compiled model and forward kinematics only. Both interval endpoints must exceed 1 mm and both adjacent unfiltered superior-force observations must be below 0.025 BW in magnitude, sustained 80 ms with a conservative 10 mm peak. Three episodes per foot are required. Existing once-counted load/alternation and protected-knee gates are additional.

The last-solver-stage force timing is explicit. No force is recomputed, no new dynamics is integrated, and no source assessment is overwritten. This remains a discrete conservative measurement, not a claim of full gait control or continuous collision clearance.
