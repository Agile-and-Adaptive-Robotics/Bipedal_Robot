# Results report: combined controller, run and not run

Controller for every trial below: BiW2Lvar+ on the Gait2392 human model, built on the W2Lvar network (888 cells, 382 inputs).
Driver: `D:\temp\queue_20261211\combo\combo_run.py` (a copy is in `scripts\`). This folder is the saved copy; the run
folders stay in `D:\temp\queue_20261211\` until this folder is committed.
Ben stopped further trials at about 04:10 on 11 December. Nothing has run since.

## Run or not run

| Ben's request | Status | Result |
|---|---|---|
| Combine what is good in my model and in the comparison models | RUN | One driver builds the combined network: designed lead or lag on the pattern cells, a separate biarticular knee and hip layer, heel contact wired to the opposite flexor rhythm cell, type Ib pathways as in the 410-cell build. Conditional build keeps the census at (888, 382, 7866) when nothing new is added |
| Modify the FSA calculation | NOT RUN | The FSA calculation was not modified and not re-run |
| Modify the PRC calculation | RUN | PRC recomputed on the combined network (`configs\prc_261.txt`, `configs\prc_base.txt`) |
| Retune until the proper range of motion and stride length | RUN, partly | Range of motion: reached in air (hip 62 degrees, knee 55 degrees). Stride length: not reached on the ground; the model steps in place (step 9 mm) |
| Stages 1 to 4 | RUN | Step 1 timing with the sensory input disconnected, step 2 sensory strengths in air, step 3 and 4 on the ground, then support reduction |
| Wean the harness off | RUN, partly | Lift weaned to zero with the trunk still held by the trunk-pitch rule (cap 1.0) and a fore-aft tether of 500 N/m and 20 N/(m/s). The harness is not off |
| Make the controller reach the leg forward | RUN | Hip flexes to 38 degrees in air and 23 to 44 degrees on the ground. The pelvis does not travel, so the stance hip never extends on the ground |
| Make the controller hold the trunk's pitch | RUN, partly | Held by the trunk-pitch rule with cap 1.0: torso 3 degrees forward, pelvis 3.2 degrees forward. The back muscles alone do not hold it; they lose leverage past about 60 degrees forward |
| Make the controller shift the weight sideways | NOT RUN | Not attempted after the stop order |
| Kinematic overlays against human walking | DONE | `figures\app_combined_overlay.pdf` |
| Neural commands, rhythm to pattern to motor layers, without and with sensory input | DONE | `figures\app_combined_neural_air.pdf`, `figures\app_combined_neural_ground.pdf` |
| GIF of the trial | DONE | `figures\walk_no_lift.gif` (trial g4r_t8_lift0, 2 to 12 s, side and front view) |
| BPA method with the FSA-fitted network on the CAD robot with BPAs | NOT RUN by me | The dissertation reports Codex's Y7 trials (a 262-cell engineering controller), not the FSA-fitted BiW2Lvar+ |
| Ben's hypotheses: heel contact straight to the rhythm cell, an excitatory type Ib interneuron, type Ib made inhibitory | RUN | Eight trials at cap 1.0. None changed the step: heel input cut, one third, or doubled gave 8 to 11 mm (reference 9 mm); type Ib flipped to inhibitory gave an identical trace; type Ib to motor neurons 50 times stronger gave an identical trace; type Ib to the rhythm and pattern cells 100 times stronger made stepping worse (5 and 1 swings) |

## What the trials showed

1. The trunk fold was not caused by contact wiring or by the sensory gains. It came from the trunk-pitch rule's cap of
   0.5 acting on a trunk joint with no spring, damper, or limit, while a leg burst pushed on it. With cap 1.0 the trunk
   holds at 10 degrees forward in 4 of 4 trials; with the target at minus 8 degrees the torso sits 3 to 5 degrees forward.
2. Contact wiring does not set the step length. Cutting every sensory synapse left the trunk held and the right leg at
   3 swings, but no wiring change lengthened the step.
3. The fore-aft tether sets the travel. Human gait travels only at 15 N/m and 20 N/(m/s) or softer; at that softness the
   trunk folds. At 500 N/m and 20 N/(m/s) the model travels 0.13 m with a 33 mm step.
4. Farthest the harness came off: trial g4r_t8_lift0 (lift 0, tether 500 and 20, trunk target minus 8 degrees). 5 right and
   4 left swings, travel 0.15 m, step 26 mm, cycle 1.21 s, torso 3 degrees forward. It fails only the measurement gate.

## Numbers of record

Air, found sensory strengths (trial air2_063): hip 13 degrees flexed at phase 0, 24 extended at 48 percent, 38 flexed at
16 percent, range 62 degrees; knee 2 degrees bent at phase 0, 57 at 71 percent, range 55 degrees; cycle 1.44 s (human 1.72 s).
Sensory input off (c1_b0261): hip range 96 degrees, knee range 57 degrees, cycle 1.79 s.
Base network (rp_s2): hip range 19 degrees, knee range 61 degrees, cycle 1.76 s.

Ground, trunk held, cap 1.0 (g4_cap1): 5 and 4 swings, travel 0.04 m, step 9 mm, cycle 1.67 s, hip 31 degrees flexed at
touchdown. Human reference: step 640 mm, cycle 1.715 s.

PRC: 1 nA shifts the rhythm by at most 1.2 percent of a cycle, 2 nA by 5.3 percent, 4 nA by 9.5 percent, and only near the
switching points. Pulses to the pattern cells never move the rhythm. At 4 nA one knee-extensor pattern burst is removed and
the next one re-locks.

All trial lines are in `tables\air_trials.txt` and `tables\ground_trials.txt`; trial names and settings are in
`configs\trial_index.json`; the step-by-step log is `CHECKPOINT.md`.

## What is in the dissertation and what is not

In Appendix D (section "Timing Set Without Sensory Input, Sensory Strengths Found in Air, and Support Removed on the
Ground"): the three air rows, the ground and support-reduction table, the overlays, and the two neural-trace figures.
Not in the dissertation: the eight wiring-trial lines (they showed no effect) and the trunk-torque calculations; both stay
here.
