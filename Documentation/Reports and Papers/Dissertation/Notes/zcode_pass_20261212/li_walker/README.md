# Li's walker: standing torque and posture stability (static analysis on Li's body)

Source of the numbers in Appendix F, Section "Standing Torque and Posture Limits of Li's Walker"
(`sec:app_li_statics`). Static evaluations of fixed postures only: nothing is stepped forward in time and no
simulation is run by these scripts.

The body is `Code\MuJoCo_SNS\spinal\w2l_li\w2l_li.xml`: Li's own project file
(`Neuromechanical_Models\Li Model\walk tester rearranged.aproj`) converted into MuJoCo with every local coordinate of
that file kept, made by `spinal\w2l_li\make_w2l_li_model.py`. A joint reading in that model is Li's angle.

## Scripts

| File | What it does |
|---|---|
| `li_statics_w2l_li.py` | The run of record. Runs the code of `li_statics.py` on `w2l_li.xml` with eighteen exact substitutions (each must match once). Writes `RESULTS.md`, `results.json`, and `tables\*.csv`. About eighteen minutes. |
| `li_statics.py` | The analysis itself (posture grids, torque needed against torque available, lean, one leg, feet apart, swing leg, sideways timing). It loads the old port file, `w2l_ground.xml`; the wrapper above redirects it. |
| `li_extra_facts.py` | Joint readings over which each muscle still pulls at full drive (`tables\T10_muscle_active_range.csv`), and how far the shank leans at each end of the ankle range with a level foot (`extra_facts.json`). |
| `li_step_limit.py` | Largest distance between the ankles with both feet flat, the hips level, and every joint inside its range, from a search over the joint ranges (`step_limit.json`, `tables\T12_leg_reach.csv`). Geometry only; the feet-apart family of the main run adds the muscle torque. |
| `li_record_timing.py` | Step timing of Li's recorded walk, read from his data file: stance, swing, and step period of each foot. Writes `tables\T9_li_record_timing.csv`. |
| `binding_flags_w2l_li.py` | From the saved tables: which condition fails one grid step outside each range quoted in the appendix ("what ends it"). |
| `compare_aproj.py`, `aproj_family.py` | Bodies, joints, muscles, and springs of Li's project and of the walker projects (`aproj_compare.json`); where their muscle settings differ. |
| `port_torque_from_t1.py` | Torque of the port's own MuJoCo muscles at a standing posture, from a `T1_muscles.csv`. |
| `binding_flags.py` | The earlier "what ends it" tool, with ranges typed for the run on the port's geometry. |

Run (environment `myo`, MuJoCo 2.3.7; `<out>` is a scratch folder outside the repo):

```
D:\Anaconda\envs\myo\python.exe -I li_record_timing.py <Li Model\DataTool_7.txt> tables\T9_li_record_timing.csv
D:\Anaconda\envs\myo\python.exe -I li_statics_w2l_li.py <out>
D:\Anaconda\envs\myo\python.exe -I li_extra_facts.py <out> <out\results.json>
D:\Anaconda\envs\myo\python.exe -I li_step_limit.py <out> <out\results.json>
D:\Anaconda\python.exe -I binding_flags_w2l_li.py <out\tables> <out\results.json>
```

`results.json`, `extra_facts.json`, `step_limit.json`, and the three large grids (`T3`, `T5`, `T6b`) are not kept in
the repo; they are regenerated on each run.

## Inputs

- Body: `spinal\w2l_li\w2l_li.xml` and `w2l_li_muscles.json` (Li's muscle settings).
- Muscle equation: AnimatLab's linear Hill-type muscle, read from its public source (`LinearHillMuscle.cpp`,
  `LengthTensionGain.cpp`, `SigmoidGain.cpp`, commit `c5b23f8898513582afb7891eb994a7bd40a89f08`), stated at the head
  of `li_statics.py`. The source files are not in the repo.
- Li's recorded step timing: `Neuromechanical_Models\Li Model\DataTool_7.txt`, read by `li_record_timing.py`. Each foot of Li's
  model has two ground-contact channels, foot and toe, and a foot is on the ground while either reports contact. The step period,
  stance duration, and duty rows of `Code\MuJoCo_SNS\spinal\reports_20261026_li_mujoco\LI_MUJOCO_20261026_REPORT.md` read one
  channel per foot; its stance and duty values are not used.

## Kept here from the run of record

`RESULTS.md` (computed values and the limits of the analysis) and `tables\T1_muscles.csv`, `T4_lean.csv`,
`T6_feet_apart.csv`, `T7_swing_leg.csv`, `T8_lateral_timing.csv`, `T9_li_record_timing.csv`, `T10_muscle_active_range.csv`,
`T12_leg_reach.csv`. Large outputs of the run are in `D:\temp\zcode_pass_20261212\li_statics_w2l_li_r2\` (scratch outside the repo).

## Why the numbers are not those of the earlier port file

The earlier MuJoCo port (`spinal\w2l_mujoco\w2l_ground.xml`) is not Li's body. Its four differences from Li's file,
with the evidence, are listed at the head of `spinal\w2l_li\make_w2l_li_model.py`:

1. Each child body's rotation was composed as if relative to the world, so the foot, the toe, and both contact pads
   are turned about the fore-aft axis (its ankle is 3.3 cm out of the leg plane and 10 cm behind the knee).
2. Box sizes were written in the order Length, Height, Width into relabeled coordinates, so thigh and shin are 42 cm
   bars along the hinge axis and the toe pad stands on edge.
3. Its root pose (0.993 m, 6.4 degrees of pitch) is not Li's (1.020 m, 10.5 degrees).
4. AnimatLab reports a hinge angle with the opposite sense to MuJoCo's for the same axis vector. The port corrected
   that for the knee only, so its hip has 12 degrees of flexion and 26 of extension, and its ankle only turns toes-up
   (its runner widened that ankle range at run time, in the port's own sign). Li's limits are hip -15 to 23, knee 0 to
   60, ankle -20 to -5, in his own angles.

Two further differences are not of the body: the port uses the muscle settings of the walker project, which differ
from Li's in eight places, and it uses AnimatLab's MaximumTension (a clamp) as the MuJoCo muscle force.

`li_statics.py` was corrected in three places while it was run on Li's body; the earlier run on the port's geometry
(`D:\temp\zcode_pass_20261212\li_statics_r2`, and the former `RESULTS.md` here) predates them and is superseded:
the pitch residual of the feet-apart solver was divided by 57.3 instead of multiplied (the solver was ill-conditioned);
the hip flexion and extension allowed followed the port's reversed sign; and the report contained sentences typed for
the port's geometry.

The back of the sole is the back edge of the heel pad. In Li's file the foot box reaches 1.0 cm behind the ankle axis
but hangs 5.4 mm above the bottom of the heel pad, so it cannot touch the ground with the foot down; the heel pad is
the lowest part of the foot and starts 0.5 cm ahead of the ankle axis. The first run on Li's body measured the sole at
the foot box and is superseded (eighteenth substitution of the wrapper).

## Time stepping with this model

The muscle motors of `w2l_li.xml` have gear -1. In MuJoCo 2.3.7 a positive force on a tendon makes it longer, so a
tension has to enter with the sign reversed; with gear 1 every muscle pushes (found 2026-12-13; `ball_tendon.py`,
`rod_muscle.py`, `muscle_turn.py` in the model folder). `animatlab_muscle.py` refuses any other gear. The static
analysis above does not use the motors and was not affected. The time-stepped tools (`stand_w2l_li.py`,
`run_w2l_li.py`, `toe_limit_test.py`, `limit_give.py`), their preregistrations, and their results are logged in
`D:\temp\w2l_li_muscles_20261213\GOAL.md` (scratch outside the repo).
