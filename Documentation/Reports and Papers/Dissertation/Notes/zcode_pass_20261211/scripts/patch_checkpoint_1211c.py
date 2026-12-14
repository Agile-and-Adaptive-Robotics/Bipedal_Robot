"""CHECKPOINT.md: correct section 7, rewrite section 10 from its heading to the end, add sections 11 and 12."""
from pathlib import Path

p = Path(r"D:\temp\queue_20261211\CHECKPOINT.md")
s = p.read_text(encoding="utf8")
old = r'''- Trial time: 110 to 135 s with five in parallel. Ben: "Run 300 if you need to." Search of 300 trials launched 01:50.'''
assert s.count(old) == 1, s.count(old)
s = s.replace(old, r'''- Trial time: 110 to 135 s with five in parallel. Ben: "Run 300 if you need to." Search of 300 trials launched about 01:30.''')
head = "## 10. Search of 300 trials (RUNNING from 01:50, about two hours)"
assert s.count(head) == 1, s.count(head)
keep = s[:s.index(head)]
new = r'''## 10. Search of 300 trials on the stage-4 setup (STOPPED at 25 trials; out of order, see section 12)
`combo\tune.py landing 300 5`: Optuna over ten factors on eleven synapse groups (hip-flexor to RF layer, RF layer to motor,
knee-extensor to RF layer, BFP-pair inhibition onto the RF layer, knee-flexor to BFP layer, BFP layer to motor,
knee-flexor pattern to bifemsh, knee pair release, hip-flexor pattern to motor, knee-extensor pattern to vasti).
Score: deficits at touchdown against the human benchmark (hip at least 27 deg flexed, knee at most 15 deg flexed, toe at
least 440 mm ahead of the pelvis), hip and knee ranges, minus 20 when accepted, plus 60 per missing swing below three.
Results append to `out\tune_landing.jsonl`; trials in `combo\runs\landing_NNN\`; log `out\tune_landing.log`.
Seeds: base (all 1.0), the combined trial above, and a stronger one.
What happened, corrected record:
- The stop rule was written down only after the launch. It was: success when an accepted trial scores 8 or less, no 10 %
  gain over 80 trials after 30, 300 trials, the 04:30 cap, or a stop file.
- The knee term of the first score was wrong (it punished straight knees and ignored bent ones). The watcher took a trial
  with the knee bent 53 deg for a success and stopped the search after 25 trials. Term corrected in `combo\scorelib.py`.
- Re-ranked with the corrected score, best of the 25: `landing_014` 29.1 (accepted 5 and 3 swings; knee bent 18 deg, hip
  23 deg flexed, toe 116 mm ahead of the pelvis, trunk leaned back 22 deg); `landing_008` 29.5 (knee bent 20 deg);
  `landing_010` 41.8 (knee bent 53 deg). These 25 trials are the only coupled evidence that the rectus pathway
  (hip-flexor pattern cell to rectus layer to motor cells, about 3 to 5 times base) straightens the knee at touchdown.
- The relaunch `landing2` (01:51) died on its first trials: the corrected score returns one number where `tune.py`
  expected two. Zero new trials. Fixed 02:13; not relaunched, because Ben ruled the order (section 12).

## 11. Step 1, timing only: search on the deafferented network, no body (RUNNING from 02:17)
Ben (02:00): the work has to separate timing from feedback, then in-air afferents, then ground-contact afferents. The
curriculum already has these as stages 1 (air, sensory input and type-Ia inhibitory cells off), 2 (air, sensory input on)
and 3 to 4 (ground). The search of section 10 ran on stage 4, so it mixed timing with feedback.
Tool `combo\tune_timing.py` (3 to 4 s per trial; 4 workers). Network: the stage-1 build, every synapse to or from the
type-Ia inhibitory interneurons and every sensory cell cut.
Targets from the reference file (Ong 0.75 m/s, 7-sample moving average): flexors are needed while the joint moves toward
flexion, extensors while it moves toward extension; the knee's loading yield (93 to 106 %) belongs to the extensors and
the ankle's stance dorsiflexion (to 63 %) to the plantarflexors, which brake them. Phase 0 = onset of the extensor rhythm
cell, which is where the coupled trials put touchdown (1 % after it).
| Group | Needed, % of stride | Duration |
| --- | --- | --- |
| Hip flexors | 55 to 81 | 26 % |
| Hip extensors | 81 to 154 | 74 % |
| Knee extensors | 0 to 37, 46 to 52, 72 to 100 | 71 % |
| Knee flexors | 37 to 46, 52 to 72 | 29 % |
| Ankle plantarflexors | 0 to 63 | 79 % |
| Ankle dorsiflexors | 64 to 100 | 21 % |
Drive of a group = sum of (excitatory conductance x open fraction of the synapse) into its motor cells, scaled by its own
modulation; synapses open linearly between 0 and 5 mV of the presynaptic cell, so a pattern cell at 2.7 mV opens 54 %.
Score = miss inside the window + spill outside it, averaged over the six groups and both legs, plus 0.5 x weakness (motor
voltage swing below 0.4 mV), plus 2 for an irregular rhythm.
Base network, right leg: hip flexors on 71 to 102 %, hip extensors 19 to 52 %, knee extensors 19 to 52 %, knee flexors
70 to 105 %, ankle plantarflexors 22 to 40 %, ankle dorsiflexors 70 to 102 %; score 0.93. Every burst is a half-cycle
long, and the knee pair is about a third of a cycle late.
Knobs (27): rhythm-to-pattern and pair inhibition for the hip, knee and ankle pairs; the pattern cells' own rhythm
(persistent-sodium conductance 0 to 12 uS, its time constant 0.05 to 0.63 s, its switch-off voltage 0 to 2 mV); the
rectus, hamstring and gastroc biarticular layers' inputs and outputs; direct rhythm-to-biarticular synapses (0 to 0.8 uS,
Deng 2023's alternative); and five pattern-to-motor groups.
Stop rule, stated before the launch: best score 0.25 or lower; no 3 % gain over 150 trials after 300; 3,000 trials or
04:30; or the file `out\STOP_TIMING`. Results: `out\tune_timing_t1.jsonl`, best so far `out\best_timing_t1.json`,
log `out\tune_timing_t1.log`, rank with `tools\rank_timing.py out\tune_timing_t1.jsonl 8`.
First reading (84 trials, 1.4 min): best 0.526 (trial 59) against 0.93 for the base. Knee flexors on 29 to 73 % (human
37 to 72), knee extensors 71 to 29 % (human 72 to 37), ankle dorsiflexors 54 to 100 %. Hip extensors still start at 7 %
instead of 81 % before. The best settings give the hip and knee pattern cells their own rhythm (persistent sodium 0.80
and 0.55 of the rhythm cells' 12 uS, switch-off voltage 0.52 mV) and use the direct rhythm-to-biarticular synapses
(0.55 and 0.41 uS). Not final.
Workflow: `dwfrun-bc788c67-80e2-4801-96cf-a6261cc227c6` (supersedes `dwfrun-08cf2251-8c20-40e7-9f32-0cdb0743bb45`) waits
for the search, ranks it, then parks for the design decision.

## 12. Ben's rulings of 02:00 (binding) and the corrected order
- "how does a backward knee angle sign even happen?" It is not backward: the knee is negative when bent (the converted
  model kept the OpenSim sign, the same as the reference files); the hip is positive when bent. `audit_signs.py`, run
  02:04: knee 4 of 4 anchors agree. Its hip rows read 0 of 4 against the raw file because the table predates the hip fix
  of 12-09 (the runner measures the hip and negates nothing); the table is to be updated.
- "What do you mean landed?" Touchdown: the moment a foot comes down and touches the ground at the end of its swing.
  Use that word.
- "don't we need to separate afferent feedback from timing, then in air afferent, then ground contact afferent?" Yes.
  Order: step 1 timing only (section 11); step 2 in-air afferents on the body (stage 2), step 1's synapses fixed, only
  sensory gains change, joint timing against the human reference; step 3 ground-contact afferents (stages 3 and 4), only
  contact gains change; then the harness weaning.
'''
p.write_text(keep + new, encoding="utf8")
print("CHECKPOINT.md updated")
