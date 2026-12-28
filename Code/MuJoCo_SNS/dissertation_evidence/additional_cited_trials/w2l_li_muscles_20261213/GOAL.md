# GOAL and CHECKPOINT: corrected W2L model (Li's walker, AnimatLab muscles), FSA redo, curriculum stages 1 to 5

Written 2026-12-13 before any run of this campaign. Scratch folder (outside the repo):
`D:\temp\w2l_li_muscles_20261213\`. Code goes under NEW names in
`D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\w2l_li\`. Existing files are not edited:
`w2l_mujoco\make_w2l_mjcf.py`, `w2l_ground.xml`, `test_w2l_ground.py`, every AnimatLab project.

## Ben's words (13 December)

- "However, if we messed up the Walker_2_Layer_CPG.aproj body then we need to fix it. The whole W2L is supposed to be Li's walker and Deng's controller."
- "Basically will need the FSA redone and curriculum stages 1-5 attempted, with a caveat to stage 5 where we keep the harness to constrain the model to sagittal motion."
- Answers to my four questions: muscles = Li's own settings; force = AnimatLab's muscle model computed each step;
  controller = bilateral RG, his 10-18 connectome (96 neurons, 204 synapses); stage 5 harness = sideways constraint only,
  legs carry the full weight.
- "I take that as a stability analysis that has to guide our gait timing." (sideways fall time: weight reaches the other
  foot 0.38 s after lift-off, passes it at 0.72 s; Li's recorded swings 0.43 to 0.57 s.)

## What is wrong with the existing port (why a new model)

1. Force: the port uses AnimatLab's MaximumTension (a clamp) as the MuJoCo muscle force. At the standing posture its
   torque is 1.3 to 11.9 times Li's (ankle 131.0 N m against 37.4 N m).
2. Muscle settings: the walker project differs from Li's file in eight places (ankle sets swapped front to back on both
   sides, right hip sets swapped with names crossed, left front hip clamp 1500 N, sigmoid A and C on hip muscles).
3. Boxes: Width and Height swapped for every box (thigh and shin are 42 cm bars along the hinge axis; foot pads on edge).
4. The muscle damping B is a joint-damping stand-in; AnimatLab carries it inside the muscle equation.

## Model definition (step 2 of the campaign)

AnimatLab's muscle, from its public source (commit c5b23f8898513582afb7891eb994a7bd40a89f08), once per physics step:
- L = polyline length through the attachment points; v = (L - L_prev) / dt
- TL(L) = max(0, 1 - ((L - L0) / Lwidth)^2);  Act(Vm) = b / (1 + exp(c (a - Vm)))  [newtons]
- dT/dt = (Kse / B) (Kpe (L - L0) + B v - (1 + Kpe / Kse) T + TL Act);  T <- T + dT/dt dt  (explicit Euler, as AnimatLab)
- tension = min(max(T, 0), MaximumTension)

In MuJoCo 2.3.7: one `<spatial>` tendon per muscle (same sites as the port), one `<motor>` per tendon with gear 1;
the tension is written to `ctrl` each physics step (1 ms, Li's PhysicsTimeStep). Joint damping 0. Toe springs stay as
the port has them (MuJoCo tendon spring, damping capped at 172 N s/m for the 1 ms step; a known deviation, stated).
Boxes: MuJoCo size (x, y, z) = AnimatLab (Length, Width, Height) along (x, z, y) of the body.

## Verification of the model before anything is tuned (each reported RUN or NOT RUN)

- V1 static torque at the standing posture with every muscle at its ceiling: joint torques must equal the static
  analysis (ankle 37.4 N m, hip 70.2, knee 44.5 N m on two feet; needed 24.1, 4.9, 5.9).
- V2 isometric step of one muscle against an independent scalar integration of the same equation (largest difference stated).
- V3 the model stands with constant postural drive: legs carry the full weight, root held sideways only, 20 s,
  joint drift reported. If it cannot stand with co-contraction at full drive, stop and report (co-contraction first).
- V4 one step of the physics with zero drive changes no tension above the passive value (no spurious forces).

## OPEN FOR BEN (blocks tuned runs, not the model build)

Motor-neuron voltage of the toolbox (0 to 5 mV scale) to AnimatLab's stimulus curve. The toolbox circuit does not run on
AnimatLab's volts, so a conversion is a modelling choice. Options:
- A. Affine map on two anchors: toolbox resting voltage to AnimatLab resting voltage (-70 mV) and toolbox full
  activation (5 mV) to -30 mV, then AnimatLab's curve with Li's a and c. (my recommendation: keeps Li's curve shape)
- B. Keep the existing rule, activation = clip(V / 5 mV, 0, 1), used as the fraction of Li's ceiling b. (drops the curve)
The runner will carry both as a switch; no tuned run is launched until Ben rules.

## Preregistration V3: standing with constant drive (written before any run; Code\MuJoCo_SNS\spinal\w2l_li\stand_w2l_li.py)

- Runs: one run for each drive in {0.000, -0.030, -0.045, -0.050, -0.060, -0.070} V to every muscle, constant for the
  run; 20 s simulated at the 1 ms step; six runs in total. No knob is changed between runs except the drive.
  Li's stimulus curve has its midpoint at -0.050 V and a motor neuron rests near -0.070 V.
- H1: at 0.000 V (every muscle at its ceiling) the model stands the whole 20 s: trunk drop under 2 cm after 0.5 s, the
  feet carry 0.95 to 1.05 of the weight over the last 2 s, the sideways rail force under 20 N on average over the last 2 s.
- H2: at -0.070 V (about one percent of the ceiling) the model falls (the 10 cm drop rule ends the run).
- Between those drives the outcome is not predicted; it is reported as found and nothing is tuned.
- Stop rule of each run: a drop of the trunk by 10 cm, or 20 s. If H1 fails, stop there and report: the body cannot
  stand even under full co-contraction, and no tuned run follows.
- The start posture is the standing posture of the static analysis. The legs carry the full weight; the rail acts on
  lateral motion, roll, and yaw only, and its force is logged.
- Cost: measured with the first run before the others are launched.

## Stages (Table 6.3 of Chapter 6), to be preregistered with numbers before each run

1. In air, deafferented: feet off the ground, every sensory pathway disconnected. Observation: rhythm, burst timing.
2. In air, afferented: Ia and II returned, Ib zero. Observation: waveform, rhythm under sensory input.
3. Standing: rhythm and pattern layers replaced by postural commands. Observation: posture, load, recovery after a push.
4. Stepping on the ground with Ib feedback, harness weaned in steps. Observation: alternating load, clearance, knee
   angles, force the harness still carried.
5. Ben's caveat: the harness only prevents sideways fall (legs carry the full weight). Observation: step timing and motion.

## Budgets, acceptance criteria, stop rules

To be written with measured numbers after the trial time is measured (pace honesty). Until then: no optimization run.

## Log

- 2026-12-13 17:20: file written. Nothing run. Next: builder, muscle class, runner; V1 to V4.
- 2026-12-13 17:40: builder and muscle class written (Code\MuJoCo_SNS\spinal\w2l_li\make_w2l_li_model.py,
  animatlab_muscle.py, verify_w2l_li_model.py). First build failed its own checks and led to the finding below.
- 2026-12-13 18:05: FINDING. The existing port (w2l_mujoco\w2l_ground.xml) is not Li's body.
  - Cause 1: the port composed each child's rotation as R_parent^T R_child; a child's LocalMatrix is already
    relative to its parent. Foot, toe, and both contact pads are rotated about their fore-aft axis: the port's ankle
    is 3.3 cm out of the leg plane and 10 cm behind the knee. In Li's file it is in the plane, under the knee.
  - Cause 2: box sizes written as (Length, Height, Width) into relabeled coordinates. AnimatLab's source
    (VsBox.cpp: new VxBox(Length, Height, Width), read 2026-12-13 from NeuroRoboticTech/AnimatLabPublicSource) puts
    Length on x, Height on y, Width on z of the body's own frame.
  - Cause 3: the port's root pose (0.993 m, 6.4 degrees of pitch) is not Li's (1.020 m, 10.5 degrees).
  - Evidence for the corrected conversion (only the root pose converted, every local coordinate verbatim):
    (a) root height 1.0200 m at Li's default pose = first value of his recorded height column (DataTool_7);
    (b) legs planar: hip, knee, ankle, toe all at y = -0.060 m;
    (c) ankle swing 0.225/0.225, ankle stance 0.247/0.247, knee swing 0.344/0.345 m against resting lengths;
    (d) keyframe with feet at 1 mm clearance puts the trunk at 0.970 m, inside his recorded 0.953 to 0.972 m;
    (e) all four hinge axes lateral in the world, same as the port's fixed axes.
  - Scratch evidence scripts in this folder: convert_variants.py, frames.py, box_world.py, lengths_check.py,
    raw_bodies2.py; source copies in dl_box\ (read only, never executed).
  - Consequence for the dissertation: the static analysis of 12 December (Appendix F, Section F.1.6, lines 100 to
    168) was computed on the port's geometry. Its numbers must be recomputed on the corrected body before delivery.
    Every existing W2L MuJoCo result in the dissertation was produced on the port's body.
  - Model rebuilt 18:05: w2l_li.xml (root 1.0200 m at the default pose, 0 contacts; 41.943 kg).
  Next: rerun the static analysis on w2l_li.xml, compare with the 12 December numbers, update Appendix F.1.6 with
  every changed number flagged; then V1 to V4; then the runner.
- 2026-12-13 19:10: SECOND FINDING, joint senses. AnimatLab reports a hinge angle with the opposite sense to
  MuJoCo's for the same axis vector (VsHingeLimit.cpp draws the limit flap at minus the limit angle; Li's knee reads
  0 to 60 in flexion). The port corrected that for the knee only (range -60 to 0). So in the port the hip has 12
  degrees of flexion and 26 of extension and the ankle only turns toes-up (dorsiflexion 3.5 to 11.5 degrees from the
  shank perpendicular). Li's angles: knee 0 to 60 flexion; hip -15 extension to 23 flexion; ankle 0 (foot level in
  his default pose, shank 10.5 degrees back) to -20 toe-down. His recorded traces agree (Figure F3: knee 0 to 50,
  ankle 0 to -20, hip held at +23 in swing).
  - Builder fixed: joint axis = -(joint local x), so a reading in w2l_li.xml is Li's angle. Verified from geometry:
    knee +10 moves the ankle back, hip +10 moves the knee forward, ankle -5..-20 pitches the sole 3..18 degrees
    toe-down with the default shank.
  - Consequence: all existing W2L MuJoCo results also ran with the hip and ankle limits meaning the opposite of
    Li's (hip flexion blocked at 12 degrees, ankle unable to plantarflex past the flat pose).
  - Consequence for the 12 December static analysis: it used the port's hip and ankle ranges as flexion-limited and
    dorsiflexion-only. Its conclusions (lean ranges, standing posture, single support, swing leg) do not carry over.
  - Static wrapper `li_statics_w2l_li.py` (in the li_walker folder): runs li_statics.py's code on w2l_li.xml with
    ten exact substitutions (model file, motor elements, Li's muscle names, port force = not available, trunk up
    axis = local y, knee grid bound). Readings' signs are measured from the model (SGN).
  19:12 static analysis on the corrected body RUNNING (D:\temp\zcode_pass_20261212\li_statics_w2l_li).
- 2026-12-13 18:22 to 18:45: static analysis on w2l_li.xml, three passes. RUN (static only, nothing stepped forward).
  - Facts of Li's model established from geometry (tools\look_model_frame.py, look_reference_geometry.py):
    model frame x forward, y lateral, z up (AnimatLab's up axis y becomes MuJoCo z); 41.943 kg; thigh 420.5 mm,
    shank 447.0 mm; sole 5 to 150 mm ahead of the ankle axis (pads), 80 mm wide; ankles at y = -60 and +60 mm.
    Ankle limits -20 to -5 in Li's readings: -12.5 puts the foot at a right angle to the shank, so with a level
    foot the shank can lean 7.5 degrees back to 7.5 degrees forward (li_extra_facts.py).
  - Standing posture (trunk upright, feet flat, every joint 1 degree inside its range): knee reading 2.5 (11.6 degrees
    between thigh and shank), shank 6.5 degrees back, hip flexion 5.1 degrees; weight 2.6 cm ahead of the ankle axis,
    3.5 cm ahead of the heel. Needed/available: two feet hip 1.4/80.0, knee 5.1/44.7, ankle 5.0/34.4 N m (smallest
    ratio 6.9); one foot hip 3.8/80.0, knee 10.3/44.7, ankle 10.2/34.4 N m (3.4). On the port's geometry the one-foot
    ankle was short (48.5 needed, 37.4 available).
  - Fixes to the analysis wrapper while running it on Li's body (li_statics_w2l_li.py, now sixteen substitutions):
    the height residual of the front leg in the feet-apart family (the lowest box corner has a kink at level and Li's
    two legs differ by one micrometer, so the solver walked away from a correct start); trunk pitch scanned to 45
    degrees forward (the admissible forward pitch reached the old edge of the grid); one-leg family from a straight
    knee; a small MuJoCo arena (the automatic size reserves 14.7 MB per saved posture and the larger grid overran
    memory); hip flexion and extension allowed now follow the measured sign of the joint (21.6 and 16.4 degrees on
    Li's body; the old formula gave the port's reversed senses).
  - OPEN FOR BEN: the corrected model keeps the frame of the port and of Li's data file (x forward, y lateral, z up,
    gravity 0 0 -9.8). His 2026-10-27 ruling asks new robot models for y up with gravity 0 -9.81 0. Not changed
    until he rules; a switch is a rigid rotation of the root pose, the ground plane, and gravity.
- 2026-12-13 19:41: THIRD FINDING, heel of the analysis (not of the model). Li's project marks the foot box, the toe box
  and both pads as collision objects (aproj_collision.py), so the model is right. The static analysis measured the back of
  the sole at the back edge of the FOOT BOX (1.0 cm behind the ankle axis). That edge hangs 5.4 mm above the bottom of the
  heel pad and cannot touch the ground with the foot down (sole_parts.py). The lowest part of the foot is the heel pad,
  whose back edge lies 0.5 cm AHEAD of the ankle axis. The sole was therefore 1.5 cm too long at the heel in every run so
  far, including the port-era run of 12 December.
  - Also measured: toe pad bottom 2.7 mm above the heel pad bottom; toe box bottom 4.3 mm above it. With the boxes level
    only the heel pad touches; a foot set down rocks about 1.8 degrees onto the toe pad.
  - Fix: wrapper substitution 18 (x_rear from the heel pad; front edge unchanged). The first corrected run
    (D:\temp\zcode_pass_20261212\li_statics_w2l_li, 19:11) is SUPERSEDED; so is the appendix section generated from it at
    19:31 (chapter holds it until the next generation).
  - 19:41 static analysis rerun RUNNING -> D:\temp\zcode_pass_20261212\li_statics_w2l_li_r2 (Windows PID 8384, ~18 min).
  - Expected direction: the backward lean, the upright knee range and the one-leg set shrink; torque numbers do not change.
  - Flat-foot step limit on the superseded run (li_step_limit.py, RUN): 11.67 cm between the ankles for any posture
    (rear leg hip 23, knee 20, ankle -5; front leg hip 23, knee 5, ankle -20: both hips and both ankles at a limit);
    10.00 cm with the weight between the feet. To be regenerated from the rerun (the rear edge of the sole enters it).
- 2026-12-13 20:15: MODEL CHANGES after the first time-stepped tests (static analysis unaffected: geometry, masses, sites and
  ranges unchanged line for line; V1 on the rebuilt model agrees with the static run to 0.000 N).
  - Joint limits: Li's are rigid springs (hip 1e9, knee and ankle 5e6 N m/rad, no damping, no restitution). With MuJoCo's
    defaults the ankle gave way 22 deg under a steady 40 N m and 77 deg under full muscle action. Limit time constant set
    to 2 ms (smallest stable at the 1 ms step): gives way 0.05 deg or less under 80 N m, up to 0.9 deg at 15 rad/s, up to
    7 deg at 100 rad/s (limit_give.py, toe_limit_test.py; results in limits\).
  - Toe springs: Li's damping is 20000 N s/m; the port capped it at 172. With 20000 the default Euler integrator diverged
    within 5 ms (tendon damping is explicit there, the toe is 64 g). Model now uses integrator "implicitfast": the same
    2 s stay bounded. Model file: <option ... integrator="implicitfast">.
- 2026-12-13 20:15: V3 RESULT. Three attempts did not count (my harness, reported as such): (1) rail roll read about the
  wrong axis (314 N m at step one), (2) toe damper divergence with Euler (model, fixed above), (3) rail read the trunk's
  velocities in the trunk's own axes (vertical taken as sideways, pitch rate as yaw). Folder of the valid run:
  stand_v3_H1_failed. Invalid ones kept: stand_v3_invalid_rail_bug, stand_v3_invalid_euler_toe,
  stand_v3_invalid_rail_velocity_axes.
  - VALID RUN, drive 0.000 V to every muscle: ENDED BY THE DROP RULE at 0.15 s. Trunk dropped 94 mm, pitched -27.6 deg;
  -  both knees at +60 (flexion limit); rail force at most 5 N (it did not interfere).
  - H1 AS WRITTEN FAILS. Cause, from the static table: with both muscles of a joint at full drive the joint feels only
    their difference: hip 10.7 N m net extension (pushes the trunk back), knee 0.5 N m net extension against 5.1 needed
    (buckles), ankle 3.5 N m net dorsiflexion. One common drive for all twelve muscles cannot stand in any body whose
    antagonists are of similar strength. The test was misdesigned; the other five drives were not run (stop rule).
- PREREGISTRATION V3b (written before the run): standing with balanced co-contraction.
  - One run, 20 s, constant stimulus per muscle, computed from the static run with no search: for each joint the muscle
    that pulls the way the joint needs is at full drive and its antagonist at the fraction that makes the net torque equal
    to the torque the joint needs on two feet (or, where that fraction would exceed one, the antagonist at full drive and
    the agonist at the fraction that does it). Fractions are converted to AnimatLab volts with the muscle equation and
    Li's curve. Left-leg values of the static run for both legs.
  - H1b: the model stands the whole 20 s: trunk drop under 2 cm after 0.5 s, feet carry 0.95 to 1.05 of the weight over
    the last 2 s, rail force under 20 N on average over the last 2 s.
  - Stop rule: a trunk drop of 10 cm or 20 s. If H1b fails, no further standing test is run in this session and Ben decides.
  - Why this is not a search: the drives come from one formula and the static table; nothing is varied between runs.
- 2026-12-13 21:40: FOURTH FINDING, and this one is mine (model, not body). The muscle motors were wired with the wrong sign.
  - In MuJoCo 2.3.7 a positive force on a tendon makes it LONGER. A motor with gear 1 and command T pushes: the joint turns
    toward the side that stretches the tendon and the tendon lengthens while the force acts. MuJoCo's own muscle element
    reports a NEGATIVE force at full activation for that reason. Evidence, nothing to interpret: a free ball tied to a fixed
    point by one tendon moves away from the point with gear 1 and toward it with gear -1 (w2l_li\ball_tendon.py); the same
    on a rod with a hinge, against MuJoCo's muscle element (rod_muscle.py). The AnimatLab importer of the earlier virtual-walker
    work already uses gear -1 for this (virtual_walker_20261031\import_virtual_walker.py, line 86).
  - make_w2l_li_model.py wrote gear="1" and animatlab_muscle.py writes the tension as the command. So in every time-stepped
    run so far all twelve muscles PUSHED. One muscle at a time, in the air, before and after (w2l_li\muscle_turn.py): before,
    the front hip muscle extended the hip and its tendon lengthened; every muscle acted against its own anatomy.
  - How it stayed hidden: V1 of the model check compared the engine's torque with MINUS the static torque and passed
    (I had written the expectation with the wrong sign). The standing trace showed the hip flexing under a net extension
    torque, which is what started this check.
  - NOT affected: the static analysis and Appendix F.1.6. li_statics.py never uses the motors: a muscle's torque is formed as
    minus the tendon's length derivative times the tension (the pull), and its inverse-dynamics check runs with commands at zero.
    Geometry, masses, sites, ranges are unchanged line for line. Not affected either: the earlier W2L models (MuJoCo's muscle
    element; the virtual-walker importer).
  - VOID: stand_v3_H1_failed (now stand_v3_invalid_muscle_sign_H1), stand_v3b (now stand_v3b_invalid_muscle_sign), the
    toe_limit_test numbers quoted at 20:15 under full muscle action, the stage-1 smoke of run_w2l_li.py.
  - Fix: MUSCLE_GEAR = -1 in the builder (model of 21:35; copy of the old one in model_before_gear_fix), a guard in
    AnimatlabMuscles that refuses any other gear, V1 expectation corrected. Rebuilt model: one muscle at a time, all six left
    muscles shorten and turn their joint as anatomy says (flexor flexes, extensor extends, front ankle dorsiflexes toward -5,
    back ankle plantarflexes toward -20). V1: engine torque = static pull to 3e-8 N m (hip -10.655, knee -0.487, ankle +3.525).
    toe_limit_test rerun: as built the knee passes by 6.6 deg and the ankle by 7.6 deg at about 100 rad/s; MuJoCo's defaults
    84 (knee), 80 (ankle), 37 (hip).
  - 21:45: V3 RERUN on the corrected model under the preregistration above, text unchanged, starting with 0.000 V. The runner's
    foot load now is the true vertical force on the foot and toe geoms (it took the raw contact number and counted any
    left-side body part). Folder: stand_v3_rerun.
- 2026-12-13 21:50: V3 RERUN, drive 0.000 V to every muscle, corrected model (folder stand_v3_rerun). ENDED BY THE DROP RULE at
  0.31 s. H1 FAILS as written, and this time the trace agrees with the static table in every direction: both ankles to the
  dorsiflexion limit (-5.0) by 0.04 s (net 3.5 N m dorsiflexion); knees fold, reading 2.5 -> 12.7 (0.15 s) -> 52.0 (0.30 s),
  the knee flexor goes slack as it shortens; hips extend 6.5 -> 3.2; trunk tips back to -31.5 deg (net 10.7 N m hip
  extension). Rail at most 6.1 N. Feet carry the weight until the fold (239 + 164 N at 0.10 s). The feet carried 63 to 65
  percent of it on the left while the weight point sat on the center line (cause not found; noted). Other five drives NOT
  RUN (stop rule).
- 2026-12-13 21:55: V3b RERUN, balanced co-contraction, same preregistered text (folder stand_v3b_rerun). Drives as computed
  from the static table: hip 88 / 100, knee 100 / 90, ankle 100 / 78 percent (agonist / antagonist).
  - Quiet from 0.1 s to about 1.4 s: trunk within 2 mm of its start height, pitch +1.5 to +2.2 deg, feet carry 407 to 411 N
    (0.991 to 1.000 of the weight), rail at most 8 N. Knees straighten to their limit (reading 0.0) and stay there; hips
    stay at +6.6; ankles sit at -5.8.
  - Then it leans forward and nothing answers: pitch 5 deg at 1.51 s, 10 deg at 1.94 s; ankle reaches its dorsiflexion
    limit (-5.0) at 1.5 s; trunk drop 20 mm at 2.34 s; ENDED BY THE DROP RULE at 2.62 s, pitch +35.6 deg. Knees and hips
    do not move during the fall (rigid body pivoting over the ankles). H1b FAILS as written (needs 20 s).
  - Reading: a fall by toppling, not by weak muscles. Constant drive gives no feedback, and the body is an inverted
    pendulum on two ankles that start 1 degree from their dorsiflexion limit. An ankle limit impact at about 1.4 s shows
    as 1.96 of the weight in the 1.0 to 1.5 s mean.
  - STOP RULE OF V3b REACHED: no further standing test in this session. Ben decides what follows (options, not run:
    a start posture with the ankle near the middle of its range; a postural controller with sensory feedback, i.e. stage 3
    as designed; both).
- STATE at 22:00: static analysis and Appendix F.1.6 stand (build z59). Model of record: w2l_li.xml of 21:35 (gear -1).
  Time-stepped results of record: the two standing runs above. NOT RUN: other drives of V3, any stepping, FSA, curriculum.
