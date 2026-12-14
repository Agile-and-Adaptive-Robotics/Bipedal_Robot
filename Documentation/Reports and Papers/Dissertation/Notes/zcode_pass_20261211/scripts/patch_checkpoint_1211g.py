"""CHECKPOINT.md: section 22 replaced by the trunk-test result; section 23 (trunk2 isolation) added."""
from pathlib import Path

p = Path(r"D:\temp\queue_20261211\CHECKPOINT.md")
s = p.read_text(encoding="utf8")
a = s.index("## 22. Trunk tests")
new = r'''## 22. Trunk tests (RUN 03:28 to 03:30, `combo\spec_trunk.json`)
Stage 4, designed timing, `air2_047` gains. `tr_psoas1`: hip-flexor pattern cell to psoas at the base conductance
(x1.0 instead of x1.67). `tr_psoas03`: x0.3. `tr_lumbar1`: lumbar restraint at its full spring (x1.0 instead of x0.05).
`tr_both`: x0.3 and full restraint.
| Trial | Evaluator | Swings r/l | Travel | Step | Hip at touchdown | Knee at touchdown | Lumbar angle at 8.3 s |
| --- | --- | --- | --- | --- | --- | --- | --- |
| g4_a47 (reference) | accepted | 5/4 | 0.07 m | 37 mm | 26 | 2 bent | -225 |
| tr_psoas1 | accepted | 5/4 | 0.07 m | 38 mm | 26 | 2 bent | -225 |
| tr_psoas03 | not accepted | 0/1 | 0 | | | | -220 |
| tr_lumbar1 | accepted | 5/4 | 0.06 m | 39 mm | 26 | 2 bent | -225 |
| tr_both | not accepted | 0/1 | 0 | | | | -220 |
Result: the hypothesis is wrong. The psoas drive and the lumbar restraint do not cause the fold: every trial folds the
same way, and lowering the psoas drive also stops the stepping.

## 23. Trunk fold, second search for the cause (RUNNING from 03:35, `combo\trunk2.json`)
Finding before the run: the in-air sensory gains were written for whole source families, so on the ground they also
scaled the trunk muscles' own pathways. In `g4_a47`: back-muscle stretch reflex (Ia_ercspn to its motor cell) x0.12,
balance ports to the trunk motor cells x0.34, the Ib family x0.15. In air the rig holds the trunk at the torso, so the
in-air search could cut those pathways at no cost. Four stage-4 trials separate the causes:
`g4_legonly` (designed timing and `air2_047` gains, gains kept off every pathway containing a trunk muscle),
`g4_legonly63` (same with `air2_063` gains), `g4_basegains` (base network, only the sensory gains, everywhere),
`g4_designbuilt` (designed timing only, every sensory synapse at its built value). Driver addition:
`experiment.scale_skip`, a list of name fragments; a scaled synapse whose source or destination name contains one keeps
its built value.
'''
s = s[:a] + new
p.write_text(s, encoding="utf8")
print("CHECKPOINT.md updated")
