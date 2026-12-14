"""CHECKPOINT.md: add sections 13 to 16 (second timing search, in-air trials on the body, step 2 search, FSA and PRC status)."""
from pathlib import Path

p = Path(r"D:\temp\queue_20261211\CHECKPOINT.md")
new = r'''
## 13. Second deafferented search (RUN, `combo\tune_timing.py t2 3000 4`, stopped by its plateau rule at 300 trials, 02:29)
Changes from the first search: a biarticular muscle counts at one joint only (hamstrings at the hip, rectus femoris at
the knee, gastrocnemii at the ankle), and two new routes from the knee-extensor pattern cell (to the hamstring layer,
0.4 uS at knob 1; to the gluteus maximus cells, 0.1 uS at knob 1).
Best `timing_0261`, score 0.433 (first search 0.485, base 0.93). Right leg, onset and offset in % of stride:
| Group | Design | Human | State |
| --- | --- | --- | --- |
| Hip flexors | 54 to 100 | 55 to 81 | starts right, lasts too long |
| Hip extensors | 8 to 55 | 81 to 154 | still starts 73 % late |
| Knee extensors | 0 to 27 and 74 to 100 | 0 to 37, 46 to 52, 72 to 100 | close |
| Knee flexors | 31 to 74 | 37 to 72 | close |
| Ankle plantarflexors | 10 to 56 | 0 to 63 | 10 % late at the start |
| Ankle dorsiflexors | 0 to 4 and 54 to 100 | 64 to 100 | starts 10 % early |
Design: rhythm-to-pattern x0.99 (hip), 1.76 (knee), 1.77 (ankle); pair inhibition x1.47, 0.83, 0.70; own rhythm of the
pattern cells: persistent sodium 7.8, 6.1 and 2.3 uS (rhythm cells 12), time constant 0.54 s, switch-off 0.22 mV; direct
rhythm-to-biarticular synapses 0.24 and 0.16 uS; rectus layer from hip-flexor x4.57, from knee-extensor x1.77, to motor
x5.87; hamstring layer from knee-flexor x0.30, from hip-extensor x27.4, to motor x0.95; gastroc layer from knee-flexor
x1.22, to motor x5.72; knee-extensor to vasti x0.85; knee-flexor to short biceps x0.65; hip-flexor to iliacus x1.67;
ankle plantarflexion cell to soleus x15.8, dorsiflexion cell to tibialis anterior x0.37. The two new routes stayed
almost unused (0.02 and 0.009 uS). Six hand-set variants with those routes strong (`combo\variants.py`,
`out\variants_261.txt`) did not start the hip extensors before phase 0 either: nothing in the wiring carries a
late-swing hip-extensor drive strong enough. Open.

## 14. The designed timing on the body, in air (RUN, `combo\runs\c1_b0261`, `c2_b0261`; base replays `rp_s1`, `rp_s2`)
Transfer: `combo\to_coupled.py` turns a timing design into a launch spec (synapse factors, new synapses, pattern-cell
currents); `combo\combo_run.py` gained `experiment.own_rhythm` for the pattern cells' persistent sodium.
Joint angles over the stride, phase 0 = onset of the right extensor rhythm cell (coupled trials put touchdown 1 %
after it). Human values from the reference file.
| Measure | Human | Base, senses off (stage 1) | Design, senses off (stage 1) | Design, senses on (stage 2) |
| --- | --- | --- | --- | --- |
| Hip at phase 0 | 33 deg flexed | 9 deg flexed | 49 deg flexed | 6 deg extended |
| Hip most extended | -20 at 54 % | -9 at 23 % | -24 at 41 % | -25 at 91 % |
| Hip most flexed | 38 at 80 % | 14 at 81 % | 72 at 74 % | 20 at 17 % |
| Hip range | 58 | 23 | 96 | 45 |
| Knee at phase 0 | 12 deg bent | 65 deg bent | 2 deg bent | 2 deg bent |
| Knee most bent | 71 deg bent at 71 % | 65 deg bent at 0 % | 59 deg bent at 58 % | 37 deg bent at 65 % |
| Knee range | 65 | 63 | 57 | 35 |
| Period | 1.715 | 1.792 | 1.792 | 1.749 |
Score `combo\airscore.py` (timing 1 point per 4 %, angles and ranges 1 point per 2 deg): base stage 1 103, base stage 2
132, design stage 1 68, design stage 2 101.
Reading: with the senses off the designed network moves the knee the human way (straight at touchdown, bent in swing;
the base had it most bent at touchdown). With the senses on at their built-in gains the knee timing holds (most bent at
65 % against 71 %) and the hip is thrown off (most bent at 17 % instead of 80 %, straight at touchdown). So the in-air
sensory gains decide the hip timing: step 2.

## 15. Step 2, in-air afferents (RUNNING from 02:33, `combo\tune_air.py air1 80 5 c2_b0261`)
Base: the designed network at stage 2. Only sensory synapse groups change: type-Ia cells (x0 to 2), type-II cells,
the Ia and II inhibitory interneurons, the Ib group, and the timing afferents. Score: the joint-timing score of section
14; 14 or less is the success level.
Stop rule, stated before the launch: score 14 or less; no 10 % gain over 20 trials after 40; 80 trials or 04:30; or the
file `out\STOP_AIR`. Results `out\tune_air_air1.jsonl`, best so far `out\best_air_air1.json`.

## 16. FSA and PRC on the combined model (status)
- FSA is the functional subnetwork approach: solving synapse conductances for a wanted response of a cell or a pathway
  (`Draft_ZCode_20261203\FSA_WORKED_EXAMPLE.tex`). NOT RUN on the combined model, and its calculation has not been
  modified. The step 1 design above comes from a search scored on nerve timing against the human windows, not from the
  conductance solver. To do: set the wanted motor-cell voltages from the muscle force the human range of motion needs
  (`fsa_backsolve.py`, `hunt_training\compliant_recruitment.py`), solve, and extend the solver's equations for pattern
  cells that carry a persistent-sodium current, which the passive equations do not cover.
- PRC (phase response to a 20 ms pulse at each phase of the cycle, on the deafferented network): `combo\prc.py`; running
  at 02:40 for the base network and for design `timing_0261`; output `out\prc_base.txt`, `out\prc_261.txt`.
'''
p.write_text(p.read_text(encoding="utf8") + new, encoding="utf8")
print("CHECKPOINT.md updated")
