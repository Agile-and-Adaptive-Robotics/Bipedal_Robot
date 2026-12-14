"""CHECKPOINT.md: section 16 replaced by the phase-response result; sections 18, 21, 22 added."""
from pathlib import Path

p = Path(r"D:\temp\queue_20261211\CHECKPOINT.md")
s = p.read_text(encoding="utf8")
a = s.index("## 16. FSA and PRC on the combined model (status)")
b = s.index("## 17. In-air ablations")
new16 = r'''## 16. FSA and PRC on the combined model
- FSA is the functional subnetwork approach: solving synapse conductances for a wanted response of a cell or a pathway
  (`Draft_ZCode_20261203\FSA_WORKED_EXAMPLE.tex`). NOT RUN on the combined model, and its calculation has not been
  modified. The step 1 design comes from a search scored on nerve timing against the human windows, not from the
  conductance solver. To do: set the wanted motor-cell voltages from the muscle force the human range of motion needs
  (`fsa_backsolve.py`, `hunt_training\compliant_recruitment.py`), solve, and extend the solver's equations for pattern
  cells that carry a persistent-sodium current.
- PRC (RUN, third run; the first two runs had a wrong onset threshold and were discarded without being used):
  `combo\prc.py`, output `out\prc_base.txt` and `out\prc_261.txt`. Deafferented network, 20 ms pulse into both cells of
  one pair at phases 0 to 90 % in steps of 10 %. Shift of the next onset in percent of the cycle; negative = later.
| Pulse into | Amplitude | Base network | Design `timing_0261` |
| --- | --- | --- | --- |
| Rhythm pair | 1 nA | 0.1 % everywhere; -1.2 % at 50 %, -0.9 % at 90 % | the same |
| Rhythm pair | 2 nA | -5.3 % at 50 %, -4.2 % at 90 %, 0.1 % elsewhere | the same |
| Rhythm pair | 4 nA | -9.5 % at 50 %, -7.4 % at 90 %, 0.1 % elsewhere | the same |
| Knee or hip pattern pair | 1 to 4 nA | rhythm never moves (0.1 %); pattern cell back on its old phase at once | rhythm never moves (0.1 %); at 4 nA a pulse at 60 to 70 % removes one burst of the knee-extensor pattern cell (-66 % then -95 %), which is back in lock at the next cycle |
The second onset after the pulse has the same shift as the first, so a shift persists and does not grow. Reading: the
rhythm pair is hard to reset (a pulse only delays it, by at most a tenth of a cycle, and only near its two switching
points); nothing a pattern layer does can move the rhythm; the designed pattern cells keep their own phase after a
pulse of up to 2 nA.

'''
s = s[:a] + new16 + s[b:]
tail = r'''
## 18b. Step 2 result (RUN, `air2`, 80 trials, ended 03:24 by its trial count)
Best `air2_063`, score 48.1 (base network at stage 2: 132; designed network with built-in sensory gains: 101). Sensory
synapse multipliers: type-Ia cells 0.0, type-II cells 0.25, Ia and II inhibitory interneurons 1.17, Ib family 0.06, IIX
cells 0.42, timing afferents 0.14, timing ports 0.37. In air, right leg, phase 0 = onset of the extensor rhythm cell:
| Measure | Human | Base, senses on | Design, senses on, built gains | Design, senses on, found gains |
| --- | --- | --- | --- | --- |
| Hip at phase 0 | 33 deg flexed | 2 deg flexed | 6 deg extended | 13 deg flexed |
| Hip most extended | -20 at 54 % | -17 at 23 % | -25 at 91 % | -24 at 48 % |
| Hip most flexed | 38 at 80 % | 2 at 0 % | 20 at 17 % | 38 at 16 % |
| Hip range | 58 | 19 | 45 | 62 |
| Knee at phase 0 | 12 deg bent | 63 deg bent | 2 deg bent | 2 deg bent |
| Knee most bent | 71 at 71 % | 63 at 0 % | 37 at 65 % | 57 at 71 % |
| Knee range | 65 | 61 | 35 | 55 |
| Cycle | 1.715 | 1.755 | 1.749 | 1.442 |
The seven best trials share the pattern: type-Ia afferent synapses at 0 to 0.27, the other families low, the Ia and II
inhibitory interneurons near their built gain. Reading: the knee now follows the human timing in air, and the hip
extends and flexes in the right order with a human-sized range. Two things are still off: the hip's peak flexion comes
at about 16 % (right after touchdown) instead of 80 % (late swing), and the cycle is 1.44 s instead of 1.72 s.

## 21. Step 3, on the ground (RUN 03:12 to 03:18: `combo\runs\g3_a47`, `g4_a47*`; spec `combo\a47.json`)
Carried to the ground: the designed timing plus the in-air gains of `air2_047` (score 68; the search's final best
`air2_063` was not yet known). `combo\to_ground.py` builds the spec. Human: step 640 mm, cycle 1.715 s, hip 33 deg
flexed and knee 12 deg bent at touchdown.
| Trial | Support | Evaluator | Swings r/l | Travel | Step | Cycle | Hip at touchdown | Knee at touchdown | Toe at touchdown | Hip range | Knee range | Lumbar angle |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| rp_s4 (base) | lift 35 % | accepted | 5/4 | 0.04 m | -4 mm | 1.79 s | 12 | 55 bent | 168 mm behind | 39 | 76 | -12 |
| g3_a47 (standing) | lift 35 % | not accepted | none | 0 | | | | | | 4 | 4 | |
| g4_a47 | lift 35 % | accepted | 5/4 | 0.07 m | 37 mm | 1.76 s | 26 | 2 bent | 516 mm ahead | 18 | 40 | -148 at 3.2 s, -225 at 8.3 s |
| g4_a47_lift57 | lift 20 % | accepted | 6/4 | 0.06 m | 26 mm | 1.49 s | 26 | 2 bent | 539 mm ahead | 20 | 39 | -220 |
| g4_a47_lift29 | lift 10 % | not accepted (measurement gate) | 5/5 | 0.07 m | 25 mm | 1.17 s | 29 | 2 bent | 561 mm ahead | 22 | 42 | -220 |
| g4_a47_lift0 | lift 0 | not accepted (measurement gate) | 5/5 | 0.09 m | 27 mm | 1.07 s | 30 | 2 bent | 578 mm ahead | 23 | 44 | -220 |
| g4_a47_softtether | lift 0, tether 15 N/m | accepted | 5/4 | -2.06 m | -363 mm | 1.28 s | 39 | 57 bent | 361 mm ahead | 31 | 71 | -206 |
| g4_a47_nolift | tether 15 N/m, no vertical spring | not accepted (contact, movement, ground, foot clearance) | 0/0 | 0.18 m | | | | | | 2 | 13 | -196 |
| g4_a47_softlateral | as before, lateral 2000 N/m | not accepted | 0/0 | 0.16 m | | | | | | 2 | 12 | -196 |
Reading: (1) On the ground the designed network steps with a straight knee and a long reach at touchdown. (2) The trunk
does not hold: the lumbar joint folds forward to about 220 deg in three seconds while the pelvis stays level (tilt 4 to
12 deg); the base keeps -12 deg. Hypothesis under test: the stronger hip-flexor drive recruits the psoas, which flexes
the lumbar spine when the leg is loaded, and the stage-4 lumbar restraint (5 % of its spring) cannot hold it. (3) The
stepping survives the lift dropping from 35 % to 20 % of body weight and passes the evaluator there; below that it still
swings but fails the evaluator's measurement gate; with a soft tether it slides backward (travel -2.06 m).

## 22. Trunk tests (RUNNING from 03:28, `combo\spec_trunk.json`)
Stage 4, designed timing, `air2_047` gains. `tr_psoas1`: hip-flexor pattern cell to psoas at the base conductance
(x1.0 instead of x1.67). `tr_psoas03`: x0.3. `tr_lumbar1`: lumbar restraint at its full spring (x1.0 instead of x0.05).
`tr_both`: x0.3 and full restraint.
'''
p.write_text(s + tail, encoding="utf8")
print("CHECKPOINT.md updated")
