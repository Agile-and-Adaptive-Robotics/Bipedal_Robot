"""CHECKPOINT.md: add section 17 (ablations in air, sign checker, costs)."""
from pathlib import Path

p = Path(r"D:\temp\queue_20261211\CHECKPOINT.md")
new = r'''
## 17. In-air ablations of the designed network (RUN 02:49 to 02:54, trials `ab_*` in `combo\runs`)
Question: with the senses on, what throws the hip off (most bent at 17 % instead of 80 %)? Stage 2, design
`timing_0261`, each trial cuts one thing. Score is the joint-timing score (section 14; lower is better).
| Trial | Cut | Score | Hip most bent | Hip most extended | Knee most bent | Hip range | Knee range |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Human | | | 38 at 80 % | -20 at 54 % | 71 at 71 % | 58 | 65 |
| c2_b0261 | nothing | 101 | 20 at 17 % | -25 at 91 % | 37 at 65 % | 45 | 35 |
| ab_sensorcells | every sensory synapse | 75 | 41 at 0 % | -21 at 53 % | 28 at 71 % | 63 | 26 |
| ab_hipports, ab_allports | joint-feedback ports to zero | 101 | unchanged | unchanged | unchanged | 45 | 35 |
| ab_hiplayer | hip feedback layers' synapses | 111 | 16 at 19 % | -24 at 90 % | 34 at 65 % | 39 | 32 |
| ab_lumbarctrl | stage-2 lumbar controls off | 105 | 18 at 18 % | -22 at 90 % | 35 at 64 % | 39 | 33 |
| ab_off_ib | Ib family | 100 | 20 at 17 % | -25 at 91 % | 38 at 65 % | 45 | 36 |
| ab_off_iain | Ia and II inhibitory interneurons | 91 | 24 at 3 % | -19 at 55 % | 23 at 69 % | 43 | 21 |
| ab_off_iix | IIX cells | 103 | 19 at 17 % | -24 at 91 % | 35 at 64 % | 43 | 33 |
| ab_off_pt | timing afferents | 101 | 20 at 17 % | -25 at 91 % | 37 at 65 % | 45 | 35 |
| ab_off_af | timing ports | 79 | 31 at 17 % | -25 at 86 % | 44 at 64 % | 56 | 42 |
| ab_only | all but IIX, timing afferents and ports | 77 | 42 at 5 % | -17 at 57 % | 25 at 69 % | 59 | 23 |
Reading: cutting every sensory synapse gives the human hip and knee phases (53 % and 71 %) but a small knee swing (26 deg).
The joint-feedback ports, the hip feedback layers and the lumbar controls play no part. The Ia and II inhibitory
interneurons and the timing ports are the two families that move the hip; each alone only partly. Ben's ruling "contact
never on antagonistic cells" applies here as a hypothesis to test: an inhibitory interneuron family that is on during
the antagonist's burst is what a phase-gated rule would remove.

## 18. Step 2 search with one knob per sensory family (RUNNING from 02:55, `combo\tune_air.py air2 80 6 c2_b0261`)
The first gain search (`air1`, 45 trials, stopped by hand at 02:53, best 54.4) had five knobs and no knob for the two
families found above, so it could not fix the hip. `air2` has seven: type-Ia cells, type-II cells, Ia and II inhibitory
interneurons, Ib family, IIX cells, timing afferents, timing ports (each x0 to 2).
Stop rule, stated before the launch: score 14 or less; no 10 % gain over 20 trials after 40; 80 trials or 04:30; or
`out\STOP_AIR`. Results `out\tune_air_air2.jsonl`, best so far `out\best_air_air2.json`.

## 19. Sign checker corrected (RUN)
`Code\MuJoCo_SNS\spinal\audit_signs.py`: the hip rows of its expectation table predated the hip-frame fix (the runner
measures the hip and negates nothing), and the table had not been put in the method's own sign convention. Real
activation from the keyframe pose on the repaired model (`tools\hip_activation_test.py`): gluteus maximus moves the hip
-27 deg (extension), iliacus +53 deg and psoas +53 deg (flexion), sartorius +17 deg, adductor longus +19 deg of
adduction, gluteus medius -3 deg, vastus lateralis +10 deg at the knee (extension), short biceps -93 deg (flexion).
Table rows for hip flexion and hip adduction, both legs, corrected; the audit now reads knee 4 of 4, hip 4 of 4 and
2 of 2, ankle, subtalar and lumbar all in agreement. Repository file changed; Ben commits.

## 20. Costs
The inventory step of the workflow (one subagent sweeping the folders Ben listed) used about 4.34 million tokens in
14 minutes and wrote `.zcode\diss_merge_20261211\INVENTORY.md` (203 lines). Reported to Ben at 02:58.
'''
p.write_text(p.read_text(encoding="utf8") + new, encoding="utf8")
print("CHECKPOINT.md updated")
