# Spiking versus nonspiking — feasibility results (recovered 2026-11-25)

Source: files written by the feasibility run on 2026-11-24 before it was cut off by a usage limit. Every number below was read from those files. Nothing in the repo or in the NeuroCampaign record folders was modified.

## B. October mirror reproduces the dissertation's mismatch

`legacy_gate2_result_run1.json` (20 s neural-only run, constant drive 2.5 nA, parameters of record from `best_walk_params.json`).

| | Nonspiking | October spiking mirror |
|---|---|---|
| Cells | 410 graded (1364 connections) | 422 = 310 spiking + 112 graded (1376 connections) |
| Rhythm period, mean | 0.39922 s | 0.62107 s |
| Rhythm period, std | 0.164 s (noisy analog detector) | 0.0016 s |
| Wall time for 20 s | 30.6 s | 252 s (0.5 ms network step, 4 sub-steps) |

Difference 55.57 %, which is the dissertation's 55.6 % (Table B4). Normalized extensor/flexor waveform RMSE 0.411.

## C1. November mechanism on its own anchor: matches

The accepted anchor (`D:\Users\Ben Bolen\NeuroCampaign_20261031\spiking\Gait_dynamic_readout_v4`) replayed through the repository's own tool path with outputs redirected to `c1_newer_anchor_run1\` and `run2\`. Source is the standing controller whose graded rhythm period is 2.132 s.

| Measure | Graded source | Spiking (November mechanism) |
|---|---|---|
| RG extensor period | 2.132 s | 2.130 s |
| RG flexor period | 2.132 s | 2.149 s |
| Duty difference | | −0.003 (extensor), +0.009 (flexor) |
| Bilateral phase error | | 0.000 |
| Within-leg flexor-after-extensor phase | | error 0.006 cycle |
| Motor-neuron voltage RMSE, standing fixture | | 6.06e-05 mV |
| Motor-neuron voltage RMSE, deafferented fixture | | 0.0228 mV |
| Fresh-process repeat | | all recorded arrays exact |

- With the repository's reviewed burst detector (hysteresis 0.7/0.3, 50 ms dwell) the result passes period, phase, waveform, and standing gates.
- The tool's original burst counter fails this run because it counts ripple peaks as separate bursts (8 to 10 "cycles" of 0.29 to 0.54 s against 3 real bursts). The repository marks that counter as under review and not yet replaced (`BURST_SCORER_REVIEW.json`, status "preview only, not accepted").
- Scope, per the repository: an electrical standing and slow-rhythm contract; bilateral fixture is in phase, not walking; no physical trial.

## C2. November mechanism on the dissertation's walking controller: cannot be built with existing code

`c2_probe_410_run2.json`. The wrapper `virtual_walker_20261031/gait_central_spiking.py` selects central populations by names starting with `RG_` or `PF_S` and asserts exactly 16. It was written for the six-synergy family.

| Configuration the dissertation compared | Cells matching the wrapper's filter | Result |
|---|---|---|
| 410-cell reference controller (constant drive) | 4 of 16 (its pattern populations are named PF_E1, PF_F1, and similar) | construction fails, assertion at line 43 |
| Suspended configuration (500 graded cells; October mirror 512 = 400 spiking + 112 graded) | 4 of 16 | construction fails |
| w2lvar (888 cells) | not passing | not constructed |

So applying the November mechanism to the walking controllers needs new model code: the wrapper has to be generalized beyond the six-synergy naming.

## Diagnosis (from the builder's own header and the calibration record)

- The October mirror replaces rhythm, pattern, and interneuron cells with leaky integrate-and-fire cells. A rhythm burst there ends when the threshold rises 4.0 mV per spike and decays with a 0.35 s time constant. In the graded network the burst ends when the slow sodium current inactivates. The two clocks are not the same mechanism.
- Its synapses were calibrated at single points: a 40 Hz train reproduces one reference motor-neuron voltage (factors 5.4087 and 1.2284), one spike-to-spike gain (1.8754), one drive scale (0.35).
- The November mechanism keeps the graded ionic currents in the central cells and adds real spikes that drive the graded synapses through a nonlinear readout, so the rhythm clock is unchanged by construction.

## Options this leaves

1. Present the spiking comparison where it holds (C1), and keep the October numbers only as the reason that mirror was retired. No new simulation.
2. Generalize the November wrapper to the walking controllers, then re-run the dissertation's three comparisons. New model code; effort not estimated.
3. Tune the October mirror to match. Each evaluation costs about 250 s of wall time for 20 s of simulation, and the suspended model was a factor of ten off in cadence.
