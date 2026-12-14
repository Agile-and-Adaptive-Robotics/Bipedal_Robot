"""CHECKPOINT.md: section 25 replaced by its result; section 26 (fore-aft tether ladder) added."""
from pathlib import Path

p = Path(r"D:\temp\queue_20261211\CHECKPOINT.md")
s = p.read_text(encoding="utf8")
a = s.index("## 25. Ground-contact and type-Ib wiring tests")
new = r'''## 25. Ground-contact and type-Ib wiring tests (RUN 03:52 to 03:55, `combo\contact1.json`)
Ben's hypotheses: that contact straight to the rhythm half-centers is the wrong call; that contact should reach an
interneuron that carries type-Ib excitation before the rhythm and pattern layers; and whether type Ib was switched from
excitatory to inhibitory in step 3.
Wiring as built (tools `contact_wiring.py`, output `out\contact_wiring_stage4.txt`), right leg:
- Opposite heel contact excites the flexor rhythm cell directly: HEEL_l to RG_F_r, 6 uS. The only interneurons that
  reach a rhythm cell are InE and InF, inhibitory, 6 uS each.
- Type Ib reaches the extensor rhythm cell and the extensor pattern cells directly but tiny: 0.00185 uS from each of
  27 muscles, against 6 uS for contact and for the inhibitory interneurons.
- At the muscle, type Ib is mostly inhibitory as built: each muscle's Ib drives an inhibitory interneuron that reduces
  that muscle (-0.0425 uS onto its motor cell); its excitatory path through the group interneurons is 0.0009 uS.
- Nothing about type Ib was switched in step 3. The only change was carrying the in-air gains, which multiplied the
  whole Ib family by 0.15 (batch A) or 0.06 (final in-air gains).
Trials, all with the trunk held (rule at cap 1.0), gains of air2_063 kept off the trunk pathways; reference g4_cap1:
| Trial | Change | Trunk | Swings r/l | Step | Cycle | Hip range | Knee range | Toe at touchdown | Evaluator |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| g4_cap1 | reference, wiring as built | held (-10) | 5/4 | 9 mm | 1.67 s | 21 | 18 | 511 mm ahead | not accepted (measurement, movement) |
| g4c_heelcut | opposite heel to flexor rhythm cut | held (-10) | 5/3 | 11 mm | 1.77 s | 11 | 17 | 515 mm | not accepted |
| g4c_heel2 | the same synapses at one third | held | 5/3 | 8 mm | 1.67 s | 21 | 17 | 512 mm | not accepted |
| g4c_heel12 | the same synapses doubled | held | 5/4 | 9 mm | 1.67 s | 21 | 18 | 511 mm | not accepted |
| g4c_centralcut | type Ia, II, Ib onto rhythm cells, InE, InF, and pattern cells cut | held | 5/4 | 12 mm | 1.77 s | 10 | 17 | 515 mm | not accepted |
| g4c_ibflip | type Ib onto extensor rhythm and pattern cells and InE made inhibitory | held | 5/4 | 9 mm | 1.67 s | 21 | 18 | 511 mm | not accepted (identical to the reference) |
| g4c_ibstrong | the same synapses excitatory, 100 times stronger | held (-11) | 5/1 | 17 mm | 1.63 s | 14 | 19 | 494 mm | not accepted (contact, foot clearance) |
| g4c_ibexc50 | excitatory type-Ib path from group interneurons to motor cells x50 | held | 5/4 | 9 mm | 1.67 s | 21 | 18 | 511 mm | not accepted (identical to the reference) |
| g4c_nosens | every sensory synapse cut | held (-13 to -18) | 3/0 | 16 mm | 1.79 s | 22 | 10 | 415 mm | not accepted (contact, foot clearance) |
Reading: (1) The contact synapse onto the rhythm half-center does not set the step: cut, a third, or doubled, the step
stays 8 to 11 mm. (2) The central type-Ib synapses are inert as built (identical trials when cut, flipped, or when the
muscle-level excitatory path is made 50 times stronger); made 100 times stronger they cost the left leg its swing.
(3) With every sensory synapse cut the legs still step (3 right swings) and the trunk holds. The small step is a
property of the designed leg output on loaded legs, not of the contact wiring. Driver addition: `experiment.flip_edges`.
Air against ground, same controller (tools `muscle_air_ground.py`, after 4 s, right leg): muscle activations are close
(short biceps 0.17 against 0.18 mean; vasti 0.19 against 0.15), but the hip swings -36 to +48 deg in air and only
+23 to +44 deg on the ground, and the knee bends to 77 deg in air and 23 deg on the ground. On the ground the stance hip
never extends: the pelvis does not travel over the planted foot (travel 0.04 m in 16 s).

## 26. Fore-aft tether ladder (RUNNING from 04:02, `combo\tether1.json`)
Known since 10 December (`D:\temp\queue_20261210\CHECKPOINT.md` sections 12 to 12e): the rig's fore-aft tether is a
1500 N per m spring and a 2000 N per m per s damper; under it the recorded human gait itself steps in place; it lets a
gait travel only at 15 N per m or less and 20 N per m per s or less. Trials now, with the trunk held and the legs
reaching forward, lift unchanged at 35 % of body weight:
`g4t_s1500_d2000` (stage-4 tether), `g4t_s1500_d200`, `g4t_s1500_d20`, `g4t_s150_d2000`, `g4t_s150_d20`, `g4t_s15_d20`,
`g4t_s500_d20`.
'''
s = s[:a] + new
p.write_text(s, encoding="utf8")
print("CHECKPOINT.md updated")
