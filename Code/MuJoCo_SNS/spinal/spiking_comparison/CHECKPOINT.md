# Spiking controller comparison

## B4 operating range and calibration

The frozen paired source peaks below 1 mV in RG-F and stays above 1.89 mV in RG-E after 2 s. A 0.7/0.3 full-scale burst test cannot assign this source a burst period. Retain its negative burst result. To test the modulation that B4 does contain, keep the original mean peak interval and also compare the smoothed RG modulations on all four channels. Use 100 ms averaging, peaks with source-defined prominence (25% of the smoothed 5th-to-95th percentile swing), 100 ms minimum separation, and 2–19.9 s scoring. Require counts within one, median periods within 20%, circular phase differences within 0.10 cycle, central chemical RMSE ≤0.20, and the same absolute burst regime. These criteria were specified after inspecting the frozen pair and before evaluating threshold variants.

The first calibration grid shifts the RG spike threshold, reset, and decoder voltage frame together by −1 through −6 mV. Six full B4 trials share one fitted scalar across sides and RG types. Minimize mean absolute log median-period ratio on four RGs plus normalized central waveform RMSE. Missing periods receive a penalty of 2. The standing-derived h timescale is fixed. No body data enter the objective. Each run saves its own trace.

All six coarse trials finished. Refine the one-dimensional minimum at shifts −4.5, −4.65, −4.8, −4.9, −5.1, −5.25, and −5.5 mV, keeping 16 cells per node. Test 64 cells at −5 mV as a separate fixed-threshold diagnostic of population averaging. Select the lowest electrical objective among the 16-cell variants, repeat it, and use it unchanged on both body trials. Keep both the transferred standing design and the B4-calibrated design in the summary.

The selected grid setting was −4.8 mV. It reduced B4 error but gave 10/0 ground loading cycles versus 6/0 graded. For one final electrical candidate, interpolate between the two adjacent RG-E modulation periods (0.405 and 0.356 s) at −4.8 and −4.9 mV to target the graded 0.374 s. Retain the same objective and gates. Use this candidate on the body only if it improves the electrical objective. The ground data do not enter the interpolation or selection.

- Confirmed easteregg2 and read the November feasibility record, October calibration and mirror, November design record, and central wrapper. Existing October and standing-anchor results are retained as historical evidence.
- Located the Table B4 constant-drive recipe, the stage-1 suspended runner, and the stage-4 ground runner. The arm experiment uses Simulink pressure and stretch feedback and measures sag under a load ramp. It has no corresponding Gait RG/PF backend or rhythm endpoint.
- The SNS-Toolbox tutorials provide spike and conductance primitives. The functional comparison concerns burst envelopes, phase, and continuous downstream outputs. The standing detector's 0.6 s minimum cycle is specific to its slow reference. Preserve all onsets for the new configurations and report the original B4 peak statistic separately.

- The three graded Gait family builders now declare rhythm and pattern roles at creation. The central wrapper consumes this metadata, in physical neuron order. The November reference uses 16 spiking somata per declared population. The three new pairs start with its frozen settings.
- Decision rules for the new pairs: B4 uses the reviewed chemical envelopes, at least three onsets, at most 20% period error per rhythmic RG, at most 0.10 cycle phase error, and at most 0.20 normalized central waveform RMSE. Retain the historical B4 mean peak interval as a separate endpoint. The suspended trial uses its registered 35% right-extensor period limit, at least three bursts, and at least half the original right knee and hip excursions. Ground uses the D7 50 N upward foot-load crossings from 2 to 16 s, the existing 0.35–2.5 s cycle interval, and 20 N contact fractions. For transfer, require the same cycling side(s), counts within one on each side, and mean period within 20% on cycling sides. The count and ground period limits are engineering choices for this comparison. Report score, knee angle, tilt, and contact fractions alongside them. All passes require finite, complete traces, active spike output, and exact fresh repetition. A frozen leg is never evidence of bilateral walking.

- Saved rhythm first graded (10000 steps, 48.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\rhythm\first\graded`.

- Saved rhythm first spiking (10000 steps, 57.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\rhythm\first\spiking`.

- Verified s3k construction (410 source cells, 192 spiking somata), renamed metadata, disabled parity, and poisoned-shadow continuation.

- Saved rhythm repeat graded (10000 steps, 6.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\rhythm\repeat\graded`.

- Verified joint construction (414 source cells, 256 spiking somata), renamed metadata, disabled parity, and poisoned-shadow continuation.

- Saved ground first graded (8000 steps, 92.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground\first\graded`.

- Saved rhythm repeat spiking (10000 steps, 12.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\rhythm\repeat\spiking`.

- Verified w2lvar construction (888 source cells, 192 spiking somata), renamed metadata, disabled parity, and poisoned-shadow continuation.

- Saved suspended first graded (18500 steps, 99.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\suspended\first\graded`.

- Saved ground first spiking (8000 steps, 102.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground\first\spiking`.

- Saved suspended first spiking (18500 steps, 113.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\suspended\first\spiking`.

- Verified syn6 construction (794 source cells, 256 spiking somata), renamed metadata, disabled parity, and poisoned-shadow continuation.

- Saved ground repeat graded (8000 steps, 47.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground\repeat\graded`.

- Saved ground repeat spiking (8000 steps, 52.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground\repeat\spiking`.

- Saved suspended repeat graded (18500 steps, 52.9 s wall) to `D:\temp\spiking_controller_pairs_20261207\suspended\repeat\graded`.

- Saved suspended repeat spiking (18500 steps, 61.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\suspended\repeat\spiking`.

- Saved rhythm first spiking (10000 steps, 16.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_4\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 16.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_2\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 16.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_5\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 16.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_3\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 16.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_1\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 17.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_6\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 15.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_4.5\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 15.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_4.65\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 15.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_4.8\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 16.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_5.5\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 12.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_4.9\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 12.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_5.1\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 13.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_5.25\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 13.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_5_n64\rhythm\first\spiking`.

- Saved rhythm repeat spiking (10000 steps, 13.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_4.8\rhythm\repeat\spiking`.

- Saved rhythm repeat spiking (10000 steps, 12.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_5\rhythm\repeat\spiking`.

- Saved rhythm repeat spiking (10000 steps, 14.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_5_n64\rhythm\repeat\spiking`.

- Saved ground first spiking (8000 steps, 54.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_4.8\ground\first\spiking`.

- Verified hunt construction (1021 source cells, 912 spiking somata), renamed metadata, disabled parity, and poisoned-shadow continuation.

- Verified deng construction (962 source cells, 832 spiking somata), renamed metadata, disabled parity, and poisoned-shadow continuation.

- Verified functional construction (980 source cells, 928 spiking somata), renamed metadata, disabled parity, and poisoned-shadow continuation.

- Saved suspended first spiking (18500 steps, 63.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_4.8\suspended\first\spiking`.

- Saved ground repeat spiking (8000 steps, 48.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_4.8\ground\repeat\spiking`.

- Saved suspended repeat spiking (18500 steps, 52.9 s wall) to `D:\temp\spiking_controller_pairs_20261207\threshold_4.8\suspended\repeat\spiking`.

- Saved rhythm first spiking (10000 steps, 10.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\interpolated\rhythm\first\spiking`.

- Saved rhythm repeat spiking (10000 steps, 10.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\interpolated\rhythm\repeat\spiking`.

- Saved ground first spiking (8000 steps, 45.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\interpolated\ground\first\spiking`.

- Saved suspended first spiking (18500 steps, 54.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\interpolated\suspended\first\spiking`.

- Saved ground repeat spiking (8000 steps, 52.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\interpolated\ground\repeat\spiking`.

- Saved suspended repeat spiking (18500 steps, 63.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\interpolated\suspended\repeat\spiking`.

- The one-parameter fit passed all four slow B4 channels, with an objective of 0.210549, but repeated the raw B4 and D7 period failures exactly. Postprocessing the saved right RG difference showed that the 331 spiking peaks became 54 at 3 ms and 50 at 4 and 5 ms. The graded trace had 50. Test a causal low-pass on the actual outgoing spike-derived RG signal at those three times, with the threshold fixed. Select the lowest neural objective among candidates that pass both B4 endpoints, then repeat and transfer it unchanged. Both the recurrence and the output use the new signal. No graded voltage enters the filter.

- All three filters passed the B4 raw interval but missed the slow peak-count gate at the preceding offset. Stop transfer for this set. The 5 ms setting minimized the same electrical objective within this set. With 5 ms fixed, test offsets −4.93, −4.96, and −4.99 mV to compensate the measured slowing, based on the earlier electrical threshold slope. Select among electrical passes by the same objective. The number of newly fitted parameters in this joint calibration is two.

- The best passing neural fit was −4.99 mV with 5 ms filter time. It passed both B4 endpoints in a fresh process. Repeated both body trials with these settings. The first D7 trace loads both feet cyclically. For an explicitly D7-selected comparison, screen seven nearby B4 settings spanning shorter filter times and offsets informed by the neural-only slope. Keep the existing physical and electrical gates. At most four further D7 tests, drawn across the passing filter times, including the other passing 5 ms setting. Choose a candidate only if both tests pass. Also inspect bilateral joint excursions, contact fractions, and knee minimum for evidence of freezing or poor movement reproduction. If none passes, close the comparison and retain the neural-only fit as the headline. Repetition of a fitted D7 trial establishes numerical repeatability only.

- Saved rhythm first spiking (10000 steps, 11.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_3\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 11.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_4\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 11.7 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 9.9 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.93\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 10.1 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.96\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 10.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.99\rhythm\first\spiking`.

- Saved rhythm repeat spiking (10000 steps, 9.7 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.99\rhythm\repeat\spiking`.

- Saved ground first spiking (8000 steps, 40.9 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.99\ground\first\spiking`.

- Saved suspended first spiking (18500 steps, 49.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.99\suspended\first\spiking`.

- Saved ground repeat spiking (8000 steps, 40.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.99\ground\repeat\spiking`.

- Saved rhythm first spiking (10000 steps, 10.1 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_1.25_offset_4.92\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 10.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_1.25_offset_4.9\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 10.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_2.5_offset_4.94\rhythm\first\spiking`.

- Saved suspended repeat spiking (18500 steps, 49.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.99\suspended\repeat\spiking`.

- Saved rhythm first spiking (10000 steps, 10.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_2_offset_4.935\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 10.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_4_offset_4.98\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 10.1 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_2_offset_4.915\rhythm\first\spiking`.

- Verified s3k construction (410 source cells, 192 spiking somata), renamed metadata, disabled parity, and poisoned-shadow continuation.

- Saved rhythm first spiking (10000 steps, 9.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_3_offset_4.965\rhythm\first\spiking`.

- Saved ground first spiking (8000 steps, 43.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.96\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 40.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_4_offset_4.98\ground\first\spiking`.

- Saved rhythm repeat spiking (10000 steps, 9.7 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.96\rhythm\repeat\spiking`.

- Saved rhythm repeat spiking (10000 steps, 9.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_4_offset_4.98\rhythm\repeat\spiking`.

- Saved ground repeat spiking (8000 steps, 41.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_5_offset_4.96\ground\repeat\spiking`.

- Saved ground repeat spiking (8000 steps, 40.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\filter_4_offset_4.98\ground\repeat\spiking`.

## Final verification

The results table is in [SUMMARY.md](SUMMARY.md). There are 63 completed run records, 39 scored comparisons, and zero failure logs under [the results directory](D:/temp/spiking_controller_pairs_20261207). The graded references in the base directory have first and fresh-repeat records. The main fitted copy uses `filter_5_offset_4.99`, with −4.99 mV RG threshold offset, 5 ms RG output filtering, and 16 somata per node.

- B4 passed both endpoints. The original mean peak interval was 0.39922 s graded and 0.38588 s spiking. The median slow modulation was 0.374 s and 0.370 s on all four RG channels. Both implementations repeated exactly.
- Suspension passed the archived cadence and movement limits at 2.108 s graded and 1.666 s spiking. Both repeated exactly.
- D7 failed. Right loading periods were 2.02733 s graded and 0.86560 s spiking. Right/left cycles were 6/0 and 10/10, respectively. Both implementations repeated exactly.
- The bounded follow-up found two other B4-compatible settings. The 4 ms/−4.98 mV and 5 ms/−4.96 mV variants also produced bilateral loading on D7. B4 and D7 records for both variants repeated exactly. No candidate satisfied all three configurations. No further physical trials are pending.
- The conditional arm comparison ends at the wrapper applicability check. The graded and spiking Simulink builders use an afferent/motor circuit and a load-ramp endpoint.
- Seven builder layouts passed the role-selection and state checks. The fitted filter passed a separate restore/poison check on the 410-cell reference. The modified and added Python modules compiled, the local summary links resolved, and the tracked code diff passed whitespace checks.

- Saved rhythm first spiking (10000 steps, 11.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_m0p5\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 11.9 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_m1\rhythm\first\spiking`.

- Saved ground first spiking (8000 steps, 40.2 s wall) to `\\?\D:\temp\spiking_controller_pairs_20261207\ground_followup\spike_pf\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 43.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\spike_rg\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 42.9 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_m0p5\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 43.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_m1\ground\first\spiking`.

- Saved rhythm first spiking (10000 steps, 8.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon256\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 9.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 12.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_p1\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 13.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_p0p5\rhythm\first\spiking`.

- Saved ground first spiking (8000 steps, 55.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon256\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 58.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024\ground\first\spiking`.

- Saved rhythm first spiking (10000 steps, 13.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon4096\rhythm\first\spiking`.

- Saved ground first spiking (8000 steps, 63.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_p1\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 62.7 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_p0p5\ground\first\spiking`.

- Saved ground first graded (8000 steps, 57.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\no_flexor_pulse\ground\first\graded`.

- Saved ground first spiking (8000 steps, 64.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\no_flexor_pulse\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 59.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon4096\ground\first\spiking`.

- Saved ground repeat graded (8000 steps, 53.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\no_flexor_pulse\ground\repeat\graded`.

- Saved ground repeat spiking (8000 steps, 56.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\no_flexor_pulse\ground\repeat\spiking`.

- Saved rhythm first spiking (10000 steps, 8.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024_tau0p5\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 9.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024_tau1\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 13.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon4096_tau0p5\rhythm\first\spiking`.

- Saved ground first spiking (8000 steps, 63.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_gain_low\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 65.1 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_gain_high\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 55.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024_tau0p5\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 59.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024_tau1\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 62.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon4096_tau0p5\ground\first\spiking`.

- Saved rhythm first spiking (10000 steps, 13.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_gain_low\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 12.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\pf_gain_high\rhythm\first\spiking`.

- Checked the axonal count decoder and disconnected central outputs at D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024_tau0p5.

- Saved rhythm first spiking (10000 steps, 8.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\basin_1034_0.495\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 8.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\basin_1014_0.495\rhythm\first\spiking`.

- Saved ground repeat spiking (8000 steps, 55.9 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024_tau0p5\ground\repeat\spiking`.

- Saved suspended first spiking (18500 steps, 61.7 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024_tau0p5\suspended\first\spiking`.

- Saved ground first spiking (8000 steps, 52.4 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\basin_1014_0.495\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 53.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\basin_1034_0.495\ground\first\spiking`.

- Saved rhythm repeat spiking (10000 steps, 8.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024_tau0p5\rhythm\repeat\spiking`.

- Saved rhythm first spiking (10000 steps, 8.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\basin_1014_0.505\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 8.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\basin_1034_0.505\rhythm\first\spiking`.

- Checked the axonal count decoder and disconnected central outputs at D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024_tau0p5.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\ground_followup\bilateral\repeat with [9, 6] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\ground_followup\bilateral\first with [9, 6] loading cycles.

- Saved suspended repeat spiking (18500 steps, 62.9 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\axon1024_tau0p5\suspended\repeat\spiking`.

- Verified fresh bilateral transfer traces and compared with the saved graded fit at D:\temp\spiking_controller_pairs_20261207\ground_followup\bilateral.

- Saved ground first spiking (8000 steps, 57.8 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\basin_1014_0.505\ground\first\spiking`.

- Saved ground first spiking (8000 steps, 57.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\ground_followup\basin_1034_0.505\ground\first\spiking`.

## Ground divergence and recovery

- Reused the archived graded, November, and historical fitted traces. The first sustained 15%-of-scale extensor RG divergence after release was 1.720 s. During 8–13 s a replay of the actual contact-reset gate reproduced the ankle command exactly. The added flexor command stayed zero graded and reached 0.235 spiking. Suppressing that boost removed left cycles in both implementations and both diagnostics reproduced exactly.
- Either layer alone could change the loading pattern. Four PF threshold shifts (−1, −0.5, +0.5, +1 mV) and two PF event-rate scales (0.8, 1.2) failed to pass both historical tests with the November soma. Every screen is stored under ground_followup.
- The alternative preserved source dendritic dynamics and transmitted central output through actual LIF axon counts. Screened 256, 1,024, and 4,096 axons, then tested 0.5–1 ms RG filtering to remove count ripple. Chose 1,024 axons and 0.5 ms on the joint B4 and D7 objectives. Historical same-drive B4, D7, and suspended comparisons and their fresh repetitions passed.
- The exact repeated values are in [SUMMARY.md](SUMMARY.md). All four ±1% sensitivity corners passed both B4 and D7, and all four ground runs produced six right cycles and zero left. The perturbed runs are sensitivity checks, not fresh-repeat pairs.
- The independent 606-cell graded controller already produced bilateral loading. Its saved nominal trajectory was reused. The new spiking transfer retained bilateral loading but missed the graded counts (9/6 versus 10/10), and its four saved NPZ files matched a fresh run exactly. No tuning used this later controller.
- Raw controls, settings, traces, and per-case comparisons are in [ground_followup](D:/temp/spiking_controller_pairs_20261207/ground_followup). The final transmission audit also verified 32-step state restoration. No simulations are pending.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\slow4096\first with [10, 9] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\n4096\first with [13, 7] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\slow16384\first with [11, 7] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\n16384\first with [8, 7] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\count0\first with [11, 10] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time0p1\first with [10, 8] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time1\first with [8, 7] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time0p01\first with [9, 8] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\reset_control\repeat with [9, 6] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\reset_control\first with [9, 6] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time10ps\first with [10, 10] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time1ns\first with [10, 10] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\through\first with [10, 10] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time100ps\first with [10, 7] loading cycles.

- Checked the axonal count decoder and disconnected central outputs at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time1ns.

- Saved rhythm first spiking (10000 steps, 9.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\time1ns\rhythm\first\spiking`.

- Saved rhythm repeat spiking (10000 steps, 9.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\time1ns\rhythm\repeat\spiking`.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin1ns_1014_lo\first with [10, 10] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin1ns_1034_lo\first with [12, 8] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time1ns\repeat with [10, 10] loading cycles.

- Verified fresh bilateral transfer traces and compared with the saved graded fit at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time1ns.

- Saved rhythm first spiking (10000 steps, 9.1 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin1ns_1014_lo\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 9.3 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin1ns_1034_lo\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 10.5 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\time10ps\rhythm\first\spiking`.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin1ns_1014_hi\first with [10, 8] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin1ns_1034_hi\first with [9, 8] loading cycles.

- Saved rhythm repeat spiking (10000 steps, 10.1 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\time10ps\rhythm\repeat\spiking`.

- Saved rhythm first spiking (10000 steps, 10.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin1ns_1014_hi\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 10.0 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin1ns_1034_hi\rhythm\first\spiking`.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin10ps_1034_lo\first with [11, 7] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin10ps_1014_hi\first with [10, 9] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin10ps_1014_lo\first with [10, 7] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time10ps\repeat with [10, 10] loading cycles.

- Saved later bilateral controller axon trial at D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin10ps_1034_hi\first with [10, 9] loading cycles.

- Verified fresh bilateral transfer traces and compared with the saved graded fit at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time10ps.

- Saved rhythm first spiking (10000 steps, 9.7 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin10ps_1034_lo\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 9.7 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin10ps_1014_lo\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 10.2 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin10ps_1014_hi\rhythm\first\spiking`.

- Saved rhythm first spiking (10000 steps, 9.6 s wall) to `D:\temp\spiking_controller_pairs_20261207\bilateral_match\basin10ps_1034_hi\rhythm\first\spiking`.

- Verified fresh bilateral transfer traces and compared with the saved graded fit at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time1ns.

- Verified fresh bilateral transfer traces and compared with the saved graded fit at D:\temp\spiking_controller_pairs_20261207\bilateral_match\time10ps.

## Verified newer bilateral controller and B4

The 9/6 count-based copy triggered a right premotor reset at 3.514 s. Suppressing this one event reduced synchronous six-angle RMS error from 22.94° to 0.49° over 3.600–3.880 s. Later contacts diverged and the intervention still finished 9/6. Feeding each central cell’s own dendritic output to the synapses in a separate control reproduced every shared graded trace and physical load channel exactly. [Causal controls](D:/temp/spiking_controller_pairs_20261207/bilateral_match/reset_test.json)

With 1,024 LIF axons per central node, the outgoing filter set to zero, and a receiver using axon identity and 1 ns spike timestamps, the 16 s harness trial produced 10/10 against 10/10. The right mean period was 0.8730 s graded and 0.8868 s spiking. The left was 1.1600 s and 1.1602 s. Worst synchronous joint RMS error was 1.356°. All four trajectory archives and the axon record matched their fresh-process repeats. B4 was 0.3992244897959184 s in both implementations and both repeated exactly. The 10 ps variant also passed both nominal comparisons in fresh processes. [Bilateral metrics](D:/temp/spiking_controller_pairs_20261207/bilateral_match/time1ns/comparison.json) · [B4 metrics](D:/temp/spiking_controller_pairs_20261207/bilateral_match/time1ns/rhythm/comparison.json)

Across the eight preannounced perturbations of axon count and timestamp spacing, 8/8 retained B4, 1/8 retained the requested cycle counts, and 0/8 reproduced the full ground trajectory within tolerance. Each corner ran once. The selected numerical settings are repeatable and sensitive. No graded controller parameters were tuned. No result in this program shows walking without a harness. [Sensitivity table](D:/temp/spiking_controller_pairs_20261207/bilateral_match/sensitivity.json) · [Loading and knee traces](D:/temp/spiking_controller_pairs_20261207/bilateral_match/bilateral_loading.png) · [Summary](SUMMARY.md)

Rendered [Stage 4](D:/temp/spiking_controller_pairs_20261207/bilateral_match/media/stage4_bilateral.gif) from the hash-verified early_bracket26 nominal 16 s graded joint coordinates and time1ns spiking joint coordinates. Rendered [B4](D:/temp/spiking_controller_pairs_20261207/bilateral_match/media/b4_constant_drive.gif) from the saved neural outputs for 2–6 s of the 20 s records. Verified 200 frames at 80 ms and 100 frames at 40 ms respectively, with a common clock in each pair. Both use the original simulated data.

Saved a B4 threshold-event capture from 2.000–2.600 s for eight fixed axons from each of the 12 central populations. Across all 1,300 replayed steps, the 12 population spike counts and 104 output traces matched the existing recording bit for bit. All emitted timestamps summed to the archived counts in each captured bin. Saved and verified the 115-frame [RG/PF raster](D:/temp/spiking_controller_pairs_20261207/bilateral_match/media/b4_rg_pf_spikes.gif), with each frame displayed for 50 ms. Relabeled the separate B4 voltage animation to identify the decoded readout. [Capture record](D:/temp/spiking_controller_pairs_20261207/bilateral_match/media/b4_rg_pf_capture.json)

- Cold W2L, public rat, and BiW2Lvar+ curriculum results, four-phase timing, synapse changes, scaled torques, and kinematics: [worked comparison](D:/temp/W2L_Deng_comparison_20261210/cold_synapse_design/SUMMARY.md).
