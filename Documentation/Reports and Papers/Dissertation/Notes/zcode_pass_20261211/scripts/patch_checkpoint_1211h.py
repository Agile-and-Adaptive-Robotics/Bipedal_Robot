"""CHECKPOINT.md: section 23 replaced by its result; sections 24 (trunk rule) and 25 (contact wiring tests) added."""
from pathlib import Path

p = Path(r"D:\temp\queue_20261211\CHECKPOINT.md")
s = p.read_text(encoding="utf8")
a = s.index("## 23. Trunk fold, second search")
new = r'''## 23. Trunk fold, second search for the cause (RUN 03:35 to 03:37, `combo\trunk2.json`)
Finding before the run: the in-air sensory gains were written for whole source families, so on the ground they also
scaled the trunk muscles' own pathways (back-muscle stretch reflex x0.12, balance ports to trunk motor cells x0.34).
| Trial | What it carries | Trunk at 8.3 s | Evaluator | Swings r/l | Step |
| --- | --- | --- | --- | --- | --- |
| g4_basegains | base network, only the sensory gains, everywhere | level (-11) | not accepted | 1/4 | -7 mm |
| g4_designbuilt | designed timing only, every sensory synapse at its built value | -209 (folded) | not accepted | 4/1 | 42 mm |
Result: the sensory gains do not fold the trunk; the leg design does, with the senses untouched. Driver addition:
`experiment.scale_skip`.

## 24. Cause of the trunk fold (from the trials' own records) and the fix (RUN 03:47 to 03:50, `combo\trunk3.json`)
Mechanism, read from `config.aligned.npz` (tools `trunk_record.py`, `trunk_generalized.py`, `trunk_balance.py`):
1. The trunk's fore-aft joint has no passive support on the ground: no spring, no damping, no limit, no applied force.
   Only the back muscles (erector spinae, 2500 N each side) and the abdominal muscles (900 N each side) act on it.
2. The trunk is held by the inherited trunk-pitch rule (`sagittal_posture`: proportional and derivative terms on the
   trunk angle driving the six trunk-muscle inputs) with its command capped at 0.5.
3. Base network: back muscles +12 to +18 N m against gravity -14 to -17 N m: a balance, with one dip to +8 N m.
4. Designed legs: at 1.5 to 1.75 s a leg burst tips the trunk (speed -0.48 rad/s). The back muscles reach the cap
   (+63 N m at 15 deg) while gravity grows to -35 N m at 15 deg and -55 N m at 31 deg. The back muscles' lever shrinks
   as the trunk bends (0.036 m at 15 deg, 0.027 m at 31 deg, about zero at 80 deg), so past about 60 deg nothing
   recovers it. The trunk wraps to -250 deg in 0.8 s.
5. In step 2 the rig holds the trunk at the torso, so this cannot show in air.
Fix tests (stage 4, designed timing, trunk-pitch rule changed as named):
| Trial | In-air gains | Rule cap | Trunk | Evaluator | Swings r/l | Step | Cycle | Hip range | Knee range |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| g4_lo63 | air2_063, kept off the trunk pathways | 0.5 | folded (-209) | not accepted | 5/4 | 22 mm | 1.69 s | 21 | 24 |
| g4_lo | air2_047, kept off the trunk pathways | 0.5 | folded (-209) | accepted | 5/4 | 37 mm | 1.75 s | 18 | 39 |
| g4_cap1 | air2_063, off the trunk pathways | 1.0 | held (-10) | not accepted (measurement, movement) | 5/4 | 9 mm | 1.67 s | 21 | 18 |
| g4_cap1_all | air2_063 everywhere | 1.0 | held (-10) | not accepted | 5/4 | 14 mm | 1.77 s | 10 | 17 |
| g4_cap1_fast | as g4_cap1, kp 30, kd 2.0 | 1.0 | held (-10) | not accepted | 5/3 | 8 mm | 1.67 s | 22 | 17 |
| g4_cap1_obl01 | as g4_cap1, abdominal share 0.1 | 1.0 | held (-10) | not accepted | 4/4 | 7 mm | 1.32 s | 17 | 17 |
Reading: (1) "hold the trunk's pitch" holds once the trunk-pitch rule may use the full drive: four of four. (2) The step
shrinks to 7 to 14 mm and the knee range to 17 to 18 deg (57 deg in air; human 65). With the trunk held, the legs step
almost in place. The trunk is held by a feedback rule on the trunk angle plus the back muscles, not by a neural pathway.

## 25. Ground-contact and type-Ib wiring tests (RUNNING from 03:56, `combo\contact1.json`)
Wiring as built (tools `contact_wiring.py`, output `out\contact_wiring_stage4.txt`), right leg:
- Opposite heel contact excites the flexor rhythm cell directly: HEEL_l to RG_F_r, 6 uS. The only interneurons that
  reach a rhythm cell are InE and InF, inhibitory, 6 uS each.
- Type Ib reaches the extensor rhythm cell and the extensor pattern cells directly but tiny: 0.00185 uS from each of
  27 muscles, against 6 uS for contact and for the inhibitory interneurons.
- At the muscle, type Ib is mostly inhibitory as built: each muscle's Ib drives an inhibitory interneuron that reduces
  that muscle (-0.0425 uS onto its motor cell); its excitatory path through the group interneurons is 0.0009 uS.
- Nothing about type Ib was switched in step 3. The only change was carrying the in-air gains, which multiplied the
  whole Ib family by 0.15 (batch A) or 0.06 (final in-air gains).
Trials, all with the trunk held (cap 1.0), gains of air2_063 kept off the trunk pathways; reference g4_cap1:
`g4c_heelcut` (opposite-heel to flexor-rhythm synapses cut), `g4c_heel2` (one third), `g4c_heel12` (doubled),
`g4c_centralcut` (type Ia, II, Ib synapses onto rhythm cells, InE, InF, and pattern cells cut),
`g4c_ibflip` (type Ib onto the extensor rhythm and pattern cells and InE made inhibitory), `g4c_ibstrong` (the same,
  excitatory, 100 times stronger), `g4c_ibexc50` (excitatory Ib path from group interneurons to motor cells x50),
`g4c_nosens` (every sensory synapse cut). Driver addition: `experiment.flip_edges`.
'''
s = s[:a] + new
p.write_text(s, encoding="utf8")
print("CHECKPOINT.md updated")
