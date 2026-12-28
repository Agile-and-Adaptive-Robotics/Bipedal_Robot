# Three vasti and biceps femoris short head in the knee reflex simulation

- Extracted four independent Gait2392 muscle paths and OpenSim equilibrium states. The model uses one motor neuron per muscle. The five synapses entering each vastus motor neuron have identical parameters across the three muscles.
- full / control, 6.2424758 s wall time, 44.999923095 degrees before, 44.999923095 to 44.999923095 degrees after
- full / ia, 5.805108 s wall time, 44.999923095 degrees before, 43.693837803 to 44.999923095 degrees after
- full / ii, 5.7301307 s wall time, 44.999923095 degrees before, 43.835928345 to 44.999923095 degrees after
- full / ib, 5.8752266 s wall time, 44.999923095 degrees before, 44.999923095 to 45.135182674 degrees after
- full / torque, 5.7938318 s wall time, 44.999923095 degrees before, 44.999923095 to 45.111661357 degrees after
- full / noII_control, 5.5253601 s wall time, 44.999759034 degrees before, 44.999758277 to 44.999759034 degrees after
- full / noII_torque, 5.6554772 s wall time, 44.999759034 degrees before, 44.999759034 to 45.111500549 degrees after
- full / flex, 5.7473679 s wall time, 44.999923095 degrees before, 44.999923095 to 45.204879217 degrees after
- full / half_ia, 6.1309015 s wall time, 44.999923095 degrees before, 44.379134260 to 44.999923095 degrees after
- full / off_control, 6.995504 s wall time, 45.000066655 degrees before, 45.000066655 to 45.000675324 degrees after
- full / off_ia, 5.9976196 s wall time, 45.000066655 degrees before, 45.000066655 to 45.000675251 degrees after
- full / off_torque, 5.8777003 s wall time, 45.000066655 degrees before, 45.000066655 to 45.408763174 degrees after
- full / fine_control, 9.3355833 s wall time, 44.999923095 degrees before, 44.999923095 to 44.999923095 degrees after
- full / fine_ia, 10.5651623 s wall time, 44.999923095 degrees before, 43.693836175 to 44.999923095 degrees after
- repeat / control, 6.2091485 s wall time, 44.999923095 degrees before, 44.999923095 to 44.999923095 degrees after
- repeat / ia, 5.7827789 s wall time, 44.999923095 degrees before, 43.693837803 to 44.999923095 degrees after
- repeat / torque, 5.6341957 s wall time, 44.999923095 degrees before, 44.999923095 to 45.111661357 degrees after
- quarter / control, 20.6228919 s wall time, 44.999923095 degrees before, 44.999923095 to 44.999923095 degrees after
- quarter / ia, 19.7079365 s wall time, 44.999923095 degrees before, 43.693835024 to 44.999923095 degrees after

- All 14 conditions completed. The three independent repeats reproduced all 64 signals exactly.
- The 1 nA to 2 nA extension ratio of 47.53% missed the two-muscle criterion of 49–51%. The 1 to 0.5 ms comparison exceeded the 0.00003° pointwise criterion. The 0.5 to 0.25 ms comparison met it at 0.0000164°. See convergence.csv and results.json.
- Verified all 32 synapses, 18 neurons, 40 physical signal paths, and the five equal inputs to each vastus motor neuron. Verified the updated replay archive and all three MATLAB preparation commands. The earlier study and replay are preserved.
