# Li's walker: standing torque, muscle capacity, and posture stability

Static analysis. No simulation was run: nothing was stepped forward in time. Every value below is a kinematic or
static evaluation of the body at a fixed posture, produced by `li_statics.py` and written here by the same script.

## 1. What was computed and what was not

| Item | Status |
|---|---|
| Body facts from Li's project file against the MuJoCo port (masses, boxes, joint positions and limits, attachments) | run (`compare_aproj.py`) |
| AnimatLab muscle equation read from the public source and evaluated with Li's settings | run (`probe_muscle_law.py`, `li_statics.py`) |
| Force that the MuJoCo port computes for the same muscles | run on a one-muscle test model (`probe_muscle_law.py`) |
| Standing postures with both feet flat: 22320 postures (knee reading 0 to its limit in 2.5 degree steps, ankle reading over its range in 0.5 degree steps, trunk pitch -60 to 12.5 in 2.5 degree steps) | run |
| Feet apart with both feet flat: 520 postures per separation, 17 separations | run (static) |
| Joint torque needed against torque available, checked against MuJoCo inverse dynamics | run; largest difference 1.6e-13 N m over all postures |
| Lean about the ankle, trunk pitch, knee bend, one-leg support, feet apart, swinging leg | run (static) |
| Sideways timing of one step: rigid body tipping about a foot edge from rest, for several stance widths, against the step timing of Li's recorded walk (`li_record_timing.py`) | run (estimate, not a simulation) |
| Time-stepped simulation, dynamics, controller, falling motion | not run |
| Passive joint stiffness from the toe springs, muscle damping | not computed (zero at rest) |
| Inertia effects during swinging | not computed |

## 2. Sources

- Body kinematics: `w2l_ground.xml` (MuJoCo port). Its masses, boxes, joint positions, limits, and attachment sites
  equal Li's own project file, `Neuromechanical_Models\Li Model\walk tester rearranged.aproj` (`aproj_compare.json`).
- Muscles: Li's settings from that project file, evaluated with AnimatLab's equation (public source, commit in
  `animatlab_source_reference\commit.txt`): steady tension = (Kse/(Kse+Kpe)) (Kpe (L - L0) + b TL(L)), with
  TL(L) = max(0, 1 - ((L - L0)/Lwidth)^2), b the sigmoid ceiling of each muscle, clamped to [0, MaximumTension].
- Li's replay: `DataTool_7.txt` in the same folder.

## 3. Body

| Quantity | Value |
|---|---|
| Mass, weight | 41.943 kg, 411.0 N |
| Trunk, each leg | 30.991 kg, 5.476 kg |
| Hip to knee, knee to ankle | 0.420 m, 0.488 m |
| Sole (heel pad back edge to toe pad front edge) | 17.0 cm: 1.0 cm behind to 16.0 cm ahead of the ankle axis |
| Foot width (contact pads), hips apart | 8.0 cm, 12.0 cm |
| Ankle axes, sideways | left -2.7 cm, right 9.3 cm from the midline (not mirror images; same in Li's file) |
| Joint limits (model angles) | hip -15 to +23, knee -60 to -0, ankle -20 to -5 degrees |
| Hip motion allowed | 11.85 degrees of flexion (thigh forward) and 26.15 of extension |
| Knee motion allowed | 0 to 60 degrees of flexion |
| Angles quoted | Knee and ankle figures in Sections 5 and 6 are the model's joint readings (zero is the model's own zero; the knee reads 2.6 degrees of flexion there). Hip flexion and trunk pitch are always measured between the limb lines. |
| Joints that move sideways | none: every hinge axis lies in the fore-aft plane (largest off-plane part 1.0e-03) |
| Li's default pose (his project file) | weight 7.1 cm behind the heel and 5.5 cm behind the ankle axis |

## 4. Muscles at the reference standing posture (left leg; right leg the same within 0.5 N)

| Muscle | Pulls toward | Length (m) | Rest length (m) | Tension at full drive (N) | Moment arm (m) | Torque (N m) | Port's force (N) |
|---|---|---|---|---|---|---|---|
| hip_L_swing | flexion | 0.138 | 0.170 | 698 | 0.106 | 74.1 | 1920 |
| knee_L_swing | flexion | 0.331 | 0.345 | 875 | 0.052 | 45.6 | 1148 |
| ankle_L_stance | plantarflexion | 0.283 | 0.247 | 1091 | 0.034 | 37.4 | 3818 |
| ankle_L_swing | dorsiflexion | 0.253 | 0.225 | 544 | 0.077 | 41.7 | 6488 |
| knee_L_stance | extension | 0.366 | 0.340 | 789 | 0.056 | 44.5 | 1399 |
| hip_L_stance | extension | 0.174 | 0.210 | 983 | 0.071 | 70.2 | 1941 |

Torque available per joint at full drive: hip 74.1 N m (flexion) and 70.2 N m (extension); knee 45.6 and 44.5 N m; ankle 41.7 (dorsiflexion) and 37.4 (plantarflexion).
Tension time constant of Li's muscles (B/(Kse+Kpe)): hip swing 12.0, knee swing 9.1, ankle stance 5.0, ankle swing 11.1, knee stance 7.3, hip stance 12.1 ms.

## 5. Standing on two feet

Reference posture: trunk upright, feet flat, every joint at least 1 degree inside its limits: knee reading 25 degrees (27.6 degrees measured), ankle reading -6.0 degrees, hip 9.4 degrees of flexion.
Weight 11.9 cm ahead of the ankle axis: 4.2 cm behind the toes, 12.9 cm ahead of the heel. Height of the weight 0.833 m.

| Joint | Torque needed (N m) | Direction | Torque available (N m) | Ratio |
|---|---|---|---|---|
| Hip | 4.9 | extension | 70.2 | 14.20 |
| Knee | 5.9 | extension | 44.5 | 7.55 |
| Ankle | 24.1 | plantarflexion | 37.4 | 1.55 |

Result: Li's muscles hold the upright two-foot posture at every joint. The ankle is the tightest (ratio 1.55).

Upright trunk with both feet flat is possible only with these joint angles:

- Knee reading: 17.5 to 32.5 degrees. Less and the ankle cannot keep the foot flat; more and the hip passes its flexion limit.
- Ankle: -12.0 to -5.0 degrees. Hip: at most 11.85 degrees of flexion.
- Weight: 10.5 to 15.9 cm ahead of the ankle axis. With an upright trunk the weight always sits near the toes.

## 6. How far it can lean, how far the joints can move (fore-aft)

- Weight may sit anywhere from 1.0 cm behind to 16.0 cm ahead of the ankle axis (17.0 cm of sole).
- The back ankle muscle holds the weight up to 18.2 cm ahead of the ankle axis on two feet and 9.1 cm on one foot.
- A rigid lean about the ankle tilts the trunk one degree per degree and moves the weight 1.4 cm per degree.
- From the reference posture: forward lean of 3.0 degrees brings the weight to the toe edge; the ankle torque would last 4.3 degrees; the ankle joint allows 14.0.
- From the reference posture: backward lean of 1.0 degrees and the ankle joint reaches its limit (weight still 11.4 cm ahead of the heel).
- Hip extensor with the legs at the reference angles: it still gives torque down to a trunk pitch of -25.0 degrees (grid step 2.5). At the reference its length is 0.174 m; it goes slack when shortened past 0.130 m.
- With hip and knee held at the reference angles, the ankle's whole range (15 degrees) pitches the trunk between +14.0 and -1.0 degrees and changes the hip height between 0.841 and 0.889 m.

Joint travel while standing on two feet (feet flat, weight over the sole, hip in range, torque sufficient):

- Knee reading: 15.0 to 55.0 degrees.
- Ankle: the whole range, -20.0 to -5.0 degrees.
- Trunk pitch: -52.5 to 7.5 degrees (negative is backward).
- Weight: -1.0 to 16.0 cm ahead of the ankle axis.
- With the leg held at the reference angles, the trunk can pitch -35.0 to -0.0 degrees; beyond that the hip reaches a limit.

## 7. Sideways

- On two feet the weight can move 10.0 cm and 10.0 cm sideways before passing a foot edge: 6.85 degrees and 6.84 degrees of tilt.
- A rigid sideways tilt of 5 degrees changes every muscle length by 2.2e-16 m: no muscle can act against a sideways tilt.
- On the left foot alone the weight starts 2.0 cm outside the foot (inner edge -2.0 cm from the midline); it would need 1.4 degrees of sideways lean just to be over that foot.
- Time for an unchecked sideways lean to grow to the foot edge, with no control: 0.96 s from 0.5 degrees, 0.76 s from 1.0 degrees, 0.55 s from 2.0 degrees, 0.43 s from 3.0 degrees. Fall time constant sqrt(h/g) = 0.29 s.
- Muscles develop tension with time constants of 5 to 12 ms (Section 4), far faster than the 0.29 s fall time.

Timing of one step, sideways (rigid-body estimate: the body tips about the inner edge of the stance foot, the weight starts at rest 2.0 cm beside that edge, feet 8 cm wide with their centers 12 cm apart, weight height 0.833 m):

- Weight reaches the near edge of the other foot after 0.38 s, its middle after 0.60 s, its far edge after 0.72 s (left foot carrying the body; right foot carrying: 0.38, 0.60, 0.72 s).
- So the other foot must come down about 0.4 to 0.7 s after the first foot lifts. Earlier and the weight is still inside it; later and the weight has passed it.
- Li's own recording (Li's recorded walk, DataTool_7.txt, read by li_record_timing.py into tables/T9_li_record_timing.csv): step period 1.28 to 1.35 s (left foot 1.28 to 1.32 s, right foot 1.28 to 1.35 s); stance 0.75 to 0.87 s; swing after lift-off 0.43 to 0.57 s (left foot 0.43 to 0.51 s, right foot 0.47 to 0.57 s). Each foot has two contact channels, foot and toe, and a foot is down while either reports contact. One channel alone reports 0.56 to 0.72 s of stance per step; that reading is not used. The estimate puts the weight 2.6 to 5.2 cm toward the next foot when it comes down; that foot spans 2 to 10 cm.
- Stance width changes the latest time, not the earliest (feet 8 cm wide, symmetric about the weight):

| Stance (distance between foot centers) | Other foot's near edge | Middle | Far edge |
|---|---|---|---|
| 10 cm | 0.38 s | 0.72 s | 0.87 s |
| 12 cm | 0.38 s | 0.60 s | 0.72 s |
| 14 cm | 0.38 s | 0.55 s | 0.65 s |
| 16 cm | 0.38 s | 0.51 s | 0.60 s |
| 18 cm | 0.38 s | 0.49 s | 0.57 s |
| 20 cm | 0.38 s | 0.48 s | 0.55 s |
| 24 cm | 0.38 s | 0.46 s | 0.51 s |
| 28 cm | 0.38 s | 0.44 s | 0.49 s |
| 32 cm | 0.38 s | 0.43 s | 0.48 s |

- This is an estimate for a rigid body tipping about a foot edge from rest, not a simulation.

## 8. One leg, and gait

One-leg support in the fore-aft plane (the other leg lifted with its hip 8 degrees and knee 30 degrees off their zero settings; grid steps: stance knee reading 5, ankle reading 0.5, trunk pitch 2.5 degrees):

- Admissible postures: 26 of 2232.
- Leg within 3.6 degrees of vertical (hip ahead of the ankle), trunk pitched -30.0 to -20.0 degrees, stance knee bent (readings) 30.0 to 35.0 degrees, weight 5.5 to 8.8 cm ahead of the ankle axis.
- Best margins in that set (trunk -25.0 degrees, leg 2.1 degrees): hip 10.1 of 27.6 N m, knee 31.0 of 43.1 N m, ankle 27.0 of 37.6 N m.
- In the reference two-foot posture the ankle falls short on one foot: 48.5 N m needed, 37.4 N m available.
- In three dimensions one-leg support is not possible without something holding the trunk sideways (Section 7).

Two feet apart along the line of walking (both feet flat, every joint inside its range, trunk pitch and knees free):

The weight can be shared between the two feet in many ways. A posture holds when at least one sampled sharing keeps each foot's pressing point inside its sole and every joint within its muscle torque. Trunk pitch, knee flexion and hip flexion are measured degrees, forward flexion positive; the knee reads 2.6 degrees more than its joint reading.

| Feet apart | Weight over the soles | Hold | Rear knee flexion | Front knee flexion | Rear hip flexion | Front hip flexion | Trunk pitch | Tightest available over needed |
|---|---|---|---|---|---|---|---|---|
| 0 cm | 122 | 63 | 27.6 to 52.6 | 27.6 to 52.6 | -14.6 to 10.4 | -14.6 to 10.4 | -30.0 to -0.0 | 1.91 |
| 5 cm | 150 | 71 | 12.6 to 52.6 | 20.2 to 54.1 | -19.6 to 7.9 | -15.2 to 11.5 | -30.0 to -5.0 | 2.10 |
| 10 cm | 132 | 79 | 17.6 to 52.6 | 27.1 to 54.8 | -24.6 to 2.9 | -15.2 to 11.8 | -30.0 to 0.0 | 1.98 |
| 15 cm | 111 | 59 | 12.6 to 52.6 | 29.2 to 54.6 | -24.6 to 0.4 | -10.5 to 11.8 | -30.0 to 0.0 | 1.89 |
| 20 cm | 76 | 50 | 2.6 to 47.6 | 31.5 to 51.1 | -24.6 to -4.6 | -7.1 to 11.3 | -30.0 to -5.0 | 1.96 |
| 25 cm | 33 | 27 | 7.6 to 42.6 | 37.4 to 48.3 | -24.6 to -9.6 | -2.3 to 11.3 | -30.0 to -10.0 | 1.90 |
| 30 cm | 7 | 7 | 17.6 to 32.6 | 41.9 to 48.7 | -24.6 to -19.6 | 3.2 to 11.1 | -25.0 to -15.0 | 1.85 |
| 35 cm | 1 | 1 | 27.6 to 27.6 | 46.8 to 46.8 | -24.6 to -24.6 | 9.2 to 9.2 | -20.0 to -20.0 | 1.90 |
| 40 cm | 0 | 0 | none | none | none | none | none | none |

- From 40 cm on, no posture on the grid keeps every joint inside its range with the weight over the soles.
- Holds up to 35 cm between the feet (grid steps: 5 cm, 5 degrees of trunk pitch, 5 degrees of knee flexion, 2.5 degrees of ankle angle). At that separation the posture with the largest torque margin has trunk pitch -20.0 degrees, knee flexion 27.6 degrees (rear leg) and 46.8 degrees (front leg), hip flexion -24.6 and 9.2 degrees, and 37 percent of the weight on the rear foot. Its tightest joint is the rear ankle (17.6 of 33.4 N m, plantarflexion).
- Feet together on the same grid: of 520 postures, 398 keep every joint inside its range, 122 of those put the weight over the soles, and 63 of those hold.
- Holds under every sampled load sharing up to 0 cm between the feet.
- Not covered: a foot on its toes or heel only, a foot not level.

Holding the swinging leg against gravity (left leg carries the body):

| Swing hip flexion | Swing knee flexion | Hip torque needed (N m) | Hip available (N m) | Knee needed (N m) | Knee available (N m) | Inside joint limits |
|---|---|---|---|---|---|---|
| -3.2 | 4.6 | 0.1 | 88.7 | 0.1 | 42.7 | yes |
| -3.2 | 32.6 | 2.5 | 46.6 | 2.5 | 49.6 | yes |
| -3.2 | 60.6 | 4.5 | 46.6 | 4.5 | 41.5 | yes |
| 3.8 | 4.6 | 2.6 | 82.9 | 0.7 | 42.7 | yes |
| 3.8 | 32.6 | 0.0 | 61.8 | 1.9 | 49.6 | yes |
| 3.8 | 60.6 | 2.2 | 61.8 | 4.0 | 41.5 | yes |
| 10.8 | 4.6 | 5.1 | 71.3 | 1.4 | 42.7 | yes |
| 10.8 | 32.6 | 2.5 | 71.3 | 1.2 | 49.6 | yes |
| 10.8 | 60.6 | 0.1 | 71.3 | 3.6 | 41.5 | yes |

Li's replay (`DataTool_7.txt`): 6.38 m of travel in 10.0 s, 0.67 m/s over 2 to 8 s; trunk height 0.953 to 0.972 m. Step timing is read from the same file by `li_record_timing.py` (`tables\T9_li_record_timing.csv`).

## 9. Limits of this analysis

- Static only. It says whether the muscles can hold a posture, not whether the controller can find or keep it.
- All torque figures use Li's own muscle settings. The walker project's settings and the MuJoCo port give other values (Section 10).
- The sideways timing is a rigid-body estimate from rest. A step that starts with sideways velocity, and the impact at touchdown, are not computed.
- Feet apart is judged with both feet flat and level and the trunk free to pitch from -30 to +30 degrees. A foot on its toes or heel only is not covered.
- The weight sharing between the feet is sampled at five points of each sole.
- One-leg support is judged in the fore-aft plane; sideways it fails for every posture.
- Posture families and their steps are listed above; narrower families between grid points are not resolved.
- The port's thigh and shin boxes are oriented wrongly (Section 10); mass positions and joint positions are not affected.
- The toe springs are not evaluated; at the aligned toe angle their force is negligible.

## 10. Side findings about the MuJoCo port (outside the request; nothing changed)

- Force scale. The port sets each muscle's force to AnimatLab's MaximumTension and writes the resting-length window into MuJoCo's
  control range. Measured on a one-muscle test model, MuJoCo 2.3.7 then computes 2.5 to 4.6 times the stated peak tension
  at the standing lengths and does not bring the force to zero at the window ends. AnimatLab's MaximumTension is only an upper clamp;
  the active tension is set by each muscle's sigmoid ceiling and the stiffness ratio (Section 4).
- Strength assignment. Each row compares the muscle on one attachment path in Li's project with the muscle on the same
  path in the walker project the port was made from. The ceiling is the sigmoid setting that sets the active tension;
  the clamp is AnimatLab's MaximumTension.

| Attachments | Li's muscle | Li: ceiling, clamp (N) | Walker project's muscle | Walker: ceiling, clamp (N) | Changes from Li's |
|---|---|---|---|---|---|
| foot_L_b to tibia_L_b_low | ankle_L_stance | 1000, 1500 | ankle_L_ext | 500, 1000 | ceiling 1000 to 500; clamp 1500 to 1000; Kse 74887 to 31900; Kpe 4493 to 4000; rest length 0.2475 to 0.22464 |
| foot_L_f to tibia_L_f_low | ankle_L_swing | 500, 1000 | ankle_L_flx | 1000, 1500 | ceiling 500 to 1000; clamp 1000 to 1500; Kse 31900 to 74887; Kpe 4000 to 4493; rest length 0.22464 to 0.2475 |
| tibia_R_b_low to foot_R_b | ankle_R_stance | 1000, 1500 | ankle_R_ext | 500, 1000 | ceiling 1000 to 500; clamp 1500 to 1000; Kse 74887 to 31900; Kpe 4493 to 4000; rest length 0.2475 to 0.22464 |
| tibia_R_f_low to foot_R_f | ankle_R_swing | 500, 1000 | ankle_R_flx | 1000, 1500 | ceiling 500 to 1000; clamp 1000 to 1500; Kse 31900 to 74887; Kpe 4000 to 4493; rest length 0.22464 to 0.2475 |
| body_L_b to femur_L_b | hip_L_stance | 1500, 1500 | hip_L_ext | 1500, 1500 | sigmoid a -0.05 to -0.07 |
| body_L_f to femur_L_f | hip_L_swing | 1000, 1000 | hip_L_flx | 1000, 1500 | clamp 1000 to 1500; sigmoid a -0.05 to -0.07; sigmoid c 200 to 100 |
| femur_R_b to Body_R_b | hip_R_stance | 1500, 1500 | hip_R_flx | 1000, 1500 | ceiling 1500 to 1000; sigmoid a -0.05 to -0.07; sigmoid c 200 to 100 |
| body_R_f to femur_R_f | hip_R_swing | 1000, 1000 | hip_R_ext | 1500, 1500 | ceiling 1000 to 1500; clamp 1000 to 1500; sigmoid a -0.05 to -0.07 |
| femur_L_f_low to knee_L to tibia_L | knee_L_stance | 800, 1500 | knee_L_ext | 800, 1500 | none |
| femur_L_b_low to tibia_L_b | knee_L_swing | 1000, 1000 | knee_L_flx | 1000, 1000 | none |
| femur_R-f_low to knee_R to tibia_R_f | knee_R_stance | 800, 1500 | knee_R_ext | 800, 1500 | none |
| femur_R_b_low to tibia_R_b | knee_R_swing | 1000, 1000 | knee_R_flx | 1000, 1000 | none |

- Evaluated at the reference posture of Section 5 with the walker project's settings. Two feet: hip 4.9 of 70.2 N m (extension), knee 5.9 of 44.5 N m (extension), ankle 24.1 of 22.3 N m (plantarflexion). Not within torque: left ankle needs 24.1 of 22.3 N m, right ankle needs 24.1 of 22.3 N m.
- Standing needs the back ankle muscle. On that path Li's project has a 1000 N ceiling and the walker project 500 N.
- Three muscle models on the same body at the reference posture. Needed: hip 4.9, knee 5.9, ankle 24.1 N m.

| Muscle model | Hip available | Knee available | Ankle available | Holds the posture |
|---|---|---|---|---|
| Li's settings, AnimatLab's equation | 70.2 | 44.5 | 37.4 | yes |
| Walker project's settings, AnimatLab's equation | 70.2 left, 43.3 right | 44.5 | 22.3 | no, the ankle is short |
| MuJoCo port as built | 138.6 | 78.8 | 131.0 | yes, ratio 5.43 |

The port's muscles are stronger than the AnimatLab muscles on the same attachment paths, by factors of 1.3 to 11.9.
- Boxes. AnimatLab's box tags map Length to x, Width to z, and Height to y. The port read Width as y and Height as z, so the thigh and
  shin boxes are 42 cm bars along the hinge axis that overlap between the legs (the known 3.4 kN wedging, knob `legcoll`), and the
  toe contact pad is an upright blade. The thigh and shin rotational inertia about the swing axis is 35 to 36 times smaller than the
  boxes in Li's project give (`probe_boxes.py`).
- The two ankle axes are not mirror images in Li's own file (left 2.7 cm, right 9.3 cm from the midline).

## Files

`li_statics.py` (this analysis), `compare_aproj.py`, `probe_muscle_law.py`, `probe_boxes.py`, `inspect_replay2.py`,
`aproj_compare.json`, `results.json`, `tables\T*.csv`, `animatlab_source_reference\`.
