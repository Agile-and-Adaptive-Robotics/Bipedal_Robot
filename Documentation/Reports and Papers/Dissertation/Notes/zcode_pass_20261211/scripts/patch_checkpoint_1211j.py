"""CHECKPOINT.md: section 26 replaced by its result; sections 27 (tilt targets and lift) and 28 (deliverables, corrections) added."""
from pathlib import Path

p = Path(r"D:\temp\queue_20261211\CHECKPOINT.md")
s = p.read_text(encoding="utf8")
a = s.index("## 26. Fore-aft tether ladder")
new = r'''## 26. Fore-aft tether ladder (RUN 03:52 to 03:55, `combo\tether1.json`)
Known since 10 December (`D:\temp\queue_20261210\CHECKPOINT.md` sections 12 to 12e): the rig's fore-aft tether is a
1500 N per m spring and a 2000 N per m per s damper; under it the recorded human gait itself steps in place; it lets a
gait travel only at 15 N per m or less and 20 N per m per s or less. Trials with the trunk held (rule at cap 1.0), lift
at 35 % of body weight, gains of air2_063 kept off the trunk pathways:
| Trial | Spring N per m | Damper N per m per s | Trunk | Swings r/l | Step | Travel | Cycle | Evaluator |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| g4t_s1500_d2000 | 1500 | 2000 | held (-10) | 5/4 | 9 mm | 0.04 m | 1.67 s | not accepted (measurement, movement) |
| g4t_s1500_d200 | 1500 | 200 | held | 5/4 | 13 mm | 0.05 m | 1.76 s | not accepted (measurement, movement) |
| g4t_s1500_d20 | 1500 | 20 | held (-12) | 4/2 | 24 mm | 0.05 m | 3.37 s | not accepted (measurement, movement, foot clearance) |
| g4t_s150_d2000 | 150 | 2000 | held | 5/4 | 9 mm | 0.03 m | 1.77 s | not accepted |
| g4t_s150_d20 | 150 | 20 | folded (-215) | 4/5 | 49 mm | 0.26 m | 1.78 s | accepted (trunk folded) |
| g4t_s15_d20 | 15 | 20 | folded (-215) | 5/2 | -6 mm | -0.03 m | 1.38 s | not accepted (measurement, foot clearance) |
| g4t_s500_d20 | 500 | 20 | held (-10) | 5/4 | 33 mm | 0.13 m | 1.77 s | not accepted (movement only) |
Reading: the tether sets the travel. With both spring and damper soft the trunk rule cannot hold the trunk (it folds,
as in batch A). With the spring at 500 N per m and the damper at 20 the trunk holds and the model travels 0.13 m in 16 s,
failing only the movement gate.

## 27. Trunk tilt targets and the lift taken off (RUN 04:02 to 04:05, `combo\record1.json`; last batch before Ben stopped tests)
Tether 500 N per m and 20 N per m per s. Ben: the tilt should be about 6 deg, not 10. The human reference files that
hold pelvis tilt are not on this machine (staging folder removed, thumb drive absent), so the target is Ben's value.
| Trial | Rule target | Torso forward | Pelvis tilt (mean) | Lift | Swings r/l | Step | Travel | Cycle | Evaluator |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| g4r_t6 | -6 | 2 | 4.0 | 35 % | 5/0 | 29 mm | 0.09 m | 1.77 s | not accepted (five gates) |
| g4r_t8 | -8 | 5 | 3.2 | 35 % | 5/0 | 28 mm | 0.09 m | 1.77 s | not accepted (five gates) |
| g4r_t10 | -10 | 9 | 1.5 | 35 % | 4/2 | 9 mm | 0.14 m | 1.36 s | not accepted |
| g4r_t8_lift20 | -8 | 4 | | 20 % | 1/1 | 81 mm | 0.08 m | 5.22 s | not accepted (five gates) |
| g4r_t8_lift10 | -8 | 4 | | 10 % | 5/2 | 75 mm | 0.16 m | 1.31 s | not accepted (measurement, foot clearance) |
| g4r_t8_lift0 | -8 | 3 | | 0 % | 5/4 | 26 mm | 0.15 m | 1.21 s | not accepted (measurement only) |
Reading: with the trunk rule target at -8 deg the torso stands 3 to 5 deg forward (Ben's "about 6"). With the lift under
the torso removed entirely (explicit support 0 N) the model completes five right and four left swings and travels
0.15 m in 16 s, failing only the measurement gate. That is the farthest the harness has come off in this campaign: no
lift, tether 500 N per m and 20 N per m per s, pelvis still held by the rig's vertical, lateral, and rotational springs,
trunk held by the trunk-angle rule. The rungs are not monotonic (lift 20 % and 10 % step worse than 0 %). GIF:
`results\walk_no_lift.gif` (trial g4r_t8_lift0, 2 to 12 s, side and front view).

## 28. Deliverables, corrections, and what was not done
- Dissertation (Ben, 04:00: no more tests; save the results; write): combined Chapter 6 cleaned; Y7 draft's foot-placement
  material ported; Appendix D section `sec:app_combined_design` added with two tables and three figures; build z22.
- Figures: `results\app_combined_overlay.(png,pdf)`, `app_combined_neural_air`, `app_combined_neural_ground`; GIF
  `results\walk_no_lift.gif`. Results copied to the repository: `Code\MuJoCo_SNS\spinal\reports_20261211\`.
- Correction to section 22: `tr_lumbar1` raised the stage restraint from 0.05 to 1.0, but that restraint acts on the
  side-bending and rotation springs of the trunk and on pelvis and hip out-of-plane joints, not on the fore-aft trunk
  joint (physical_eval.py restricts those coordinates only). That trial could not affect the fold; the fore-aft joint
  has no spring at any setting (section 24).
- Not run: FSA on the combined model (not modified, not run); a contact-gain search (eight wiring trials showed the step
  does not depend on the contact or type-Ib wiring); any trial without the tether; a trial with the trunk held by a
  neural pathway instead of the trunk-angle rule; the BPA method with the fitted network on the CAD robot (Codex's Y7
  draft carries its own foot-placement result, ported unverified).
'''
s = s[:a] + new
p.write_text(s, encoding="utf8")
print("CHECKPOINT.md updated")
