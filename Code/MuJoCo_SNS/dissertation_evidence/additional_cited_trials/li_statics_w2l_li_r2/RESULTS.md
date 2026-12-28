# Li's walker: standing torque, muscle capacity, and posture stability

Static analysis. No simulation was run: nothing was stepped forward in time. Every value below is a kinematic or
static evaluation of the body at a fixed posture, produced by `li_statics.py` and written here by the same script.

## 1. What was computed and what was not

| Item | Status |
|---|---|
| Body facts of the model of this run (masses, boxes, joint positions and limits, attachments) | run |
| AnimatLab muscle equation read from the public source and evaluated with Li's settings | run (`probe_muscle_law.py`, `li_statics.py`) |
| Force that the MuJoCo port computes for the same muscles | run on a one-muscle test model (`probe_muscle_law.py`) |
| Standing postures with both feet flat: 31992 postures (knee and ankle readings and trunk pitch in fixed steps, see sym_grid) | run |
| Feet apart with both feet flat: 324 postures per separation, 17 separations | run (static) |
| Joint torque needed against torque available, checked against MuJoCo inverse dynamics | run; largest difference 2.3e-13 N m over all postures |
| Lean about the ankle, trunk pitch, knee bend, one-leg support, feet apart, swinging leg | run (static) |
| Sideways timing of one step: rigid body tipping about a foot edge from rest, for several stance widths, against the step timing of Li's recorded walk (`li_record_timing.py`) | run (estimate, not a simulation) |
| Time-stepped simulation, dynamics, controller, falling motion | not run |
| Passive joint stiffness from the toe springs, muscle damping | not computed (zero at rest) |
| Inertia effects during swinging | not computed |

## 2. Sources

- Body kinematics: the MuJoCo model named under `body_xml` in results.json, here `w2l_li.xml`.
  Muscle settings: Li's own project file, `D:/GitHub/Bipedal_Robot/Neuromechanical_Models/Li Model/walk tester rearranged.aproj`.
- Muscles: Li's settings from that project file, evaluated with AnimatLab's equation (public source, commit in
  `animatlab_source_reference\commit.txt`): steady tension = (Kse/(Kse+Kpe)) (Kpe (L - L0) + b TL(L)), with
  TL(L) = max(0, 1 - ((L - L0)/Lwidth)^2), b the sigmoid ceiling of each muscle, clamped to [0, MaximumTension].
- Li's replay: `DataTool_7.txt` in the same folder.

## 3. Body

| Quantity | Value |
|---|---|
| Mass, weight | 41.943 kg, 411.0 N |
| Trunk, each leg | 30.991 kg, 5.476 kg |
| Hip to knee, knee to ankle | 0.420 m, 0.447 m |
| Sole (heel pad back edge to toe pad front edge) | 14.9 cm: -0.5 cm behind to 15.4 cm ahead of the ankle axis |
| Foot width (contact pads), hips apart | 8.0 cm, 12.0 cm |
| Ankle axes, sideways | left -6.0 cm, right 6.0 cm from the midline (mirror images) |
| Joint limits (model angles) | hip -15 to +23, knee 0 to 60, ankle -20 to -5 degrees |
| Hip motion allowed | 21.57 degrees of flexion (thigh forward) and 16.43 of extension |
| Knee motion allowed | 0 to 60 degrees of flexion |
| Angles quoted | Knee and ankle figures in Sections 5 and 6 are the model's joint readings (zero is the model's own zero; the knee reads 9.1 degrees of flexion there). Hip flexion and trunk pitch are always measured between the limb lines. |
| Joints that move sideways | none: every hinge axis lies in the fore-aft plane (largest off-plane part 1.0e-03) |
| Li's default pose (his project file) | weight 7.1 cm behind the heel and 5.5 cm behind the ankle axis |

## 4. Muscles at the reference standing posture (left leg; right leg the same within 0.5 N)

| Muscle | Pulls toward | Length (m) | Rest length (m) | Tension at full drive (N) | Moment arm (m) | Torque (N m) | Port's force (N) |
|---|---|---|---|---|---|---|---|
| hip_L_swing | flexion | 0.152 | 0.170 | 832 | 0.083 | 69.3 | nan |
| knee_L_swing | flexion | 0.342 | 0.345 | 930 | 0.048 | 44.2 | nan |
| ankle_L_swing | dorsiflexion | 0.233 | 0.225 | 474 | 0.080 | 37.9 | nan |
| ankle_L_stance | plantarflexion | 0.244 | 0.247 | 927 | 0.037 | 34.4 | nan |
| knee_L_stance | extension | 0.350 | 0.340 | 787 | 0.057 | 44.7 | nan |
| hip_L_stance | extension | 0.168 | 0.210 | 858 | 0.093 | 80.0 | nan |

Torque available per joint at full drive: hip 69.3 N m (flexion) and 80.0 N m (extension); knee 44.2 and 44.7 N m; ankle 37.9 (dorsiflexion) and 34.4 (plantarflexion).
Tension time constant of Li's muscles (B/(Kse+Kpe)): hip swing 12.0, knee swing 9.1, ankle swing 11.1, ankle stance 5.0, knee stance 7.3, hip stance 12.1 ms.

## 5. Standing on two feet

Reference posture: trunk upright, feet flat, every joint at least 1 degree inside its limits: knee reading 2.5 degrees (11.6 degrees measured), ankle reading -6.0 degrees, hip 5.1 degrees of flexion.
Weight 2.6 cm ahead of the ankle axis: 12.9 cm behind the toes, 2.1 cm ahead of the heel. Height of the weight 0.856 m.

| Joint | Torque needed (N m) | Direction | Torque available (N m) | Ratio |
|---|---|---|---|---|
| Hip | 1.4 | extension | 80.0 | 58.35 |
| Knee | 5.1 | extension | 44.7 | 8.76 |
| Ankle | 5.0 | plantarflexion | 34.4 | 6.93 |

Result: Li's muscles hold the upright two-foot posture at every joint. The tightest joint is the ankle (ratio 6.93).

Upright trunk with both feet flat is possible only with these joint angles:

- Knee reading: 0.0 to 7.5 degrees.
- Ankle: -8.5 to -5.0 degrees.
- Weight: 0.6 to 5.4 cm ahead of the ankle axis, that is 0.1 cm ahead of the heel to 10.0 cm behind the toes.

## 6. How far it can lean, how far the joints can move (fore-aft)

- Weight may sit anywhere from -0.5 cm behind to 15.4 cm ahead of the ankle axis (14.9 cm of sole).
- The back ankle muscle holds the weight up to 16.7 cm ahead of the ankle axis on two feet and 8.4 cm on one foot.
- A rigid lean about the ankle tilts the trunk one degree per degree and moves the weight 1.4 cm per degree.
- From the reference posture: forward lean of 1.0 degrees of ankle rotation, stopped by the ankle joint limit. Weight over the sole: never fails inside the ankle range; torque of all muscles sufficient on two feet: never fails inside the ankle range; on one foot: never fails inside the ankle range; the ankle joint allows 1.0 degrees.
  At the end of the forward lean the weight is 4.0 cm ahead of the ankle axis, 3.5 cm behind the heel and 11.5 cm ahead of the toes; the trunk is at +1.0 degrees.
- From the reference posture: backward lean of 1.5 degrees of ankle rotation, stopped by the muscles or the sole edge (com_over_support). Weight over the sole: 1.5 degrees after which it fails; torque of all muscles sufficient on two feet: never fails inside the ankle range; on one foot: 8.8 degrees after which it fails; the ankle joint allows 14.0 degrees.
  At the end of the backward lean the weight is 0.4 cm ahead of the ankle axis, -0.1 cm behind the heel and 15.0 cm ahead of the toes; the trunk is at -1.5 degrees.
- Hip extensor with the legs at the reference angles: it still gives torque down to a trunk pitch of -15.0 degrees (grid step 2.5). At the reference its length is 0.168 m; it goes slack when shortened past 0.130 m.
- With hip and knee held at the reference angles, the ankle's whole range (15 degrees) pitches the trunk between -14.0 and +1.0 degrees and changes the hip height between 0.891 and 0.913 m.

Joint travel while standing on two feet (feet flat, weight over the sole, hip in range, torque sufficient):

- Knee reading: 0.0 to 7.5 degrees.
- Ankle: -9.5 to -5.0 degrees.
- Trunk pitch: -22.5 to 20.0 degrees (negative is backward).
- Weight: 0.5 to 6.9 cm ahead of the ankle axis.
- With the leg held at the reference angles, the trunk can pitch -20.0 to 15.0 degrees; beyond that the hip reaches a limit.

## 7. Sideways

- On two feet the weight can move 10.0 cm and 10.0 cm sideways before passing a foot edge: 6.66 degrees and 6.66 degrees of tilt.
- A rigid sideways tilt of 5 degrees changes every muscle length by 2.5e-16 m: no muscle can act against a sideways tilt.
- On the left foot alone the weight starts 2.0 cm outside the foot (inner edge -2.0 cm from the midline); it would need 1.3 degrees of sideways lean just to be over that foot.
- Time for an unchecked sideways lean to grow to the foot edge, with no control: 0.97 s from 0.5 degrees, 0.76 s from 1.0 degrees, 0.55 s from 2.0 degrees, 0.42 s from 3.0 degrees. Fall time constant sqrt(h/g) = 0.30 s.
- Muscles develop tension with time constants of 5 to 12 ms (Section 4), far faster than the 0.30 s fall time.

Timing of one step, sideways (rigid-body estimate: the body tips about the inner edge of the stance foot, the weight starts at rest 2.0 cm beside that edge, feet 8 cm wide with their centers 12 cm apart, weight height 0.856 m):

- Weight reaches the near edge of the other foot after 0.39 s, its middle after 0.61 s, its far edge after 0.73 s (left foot carrying the body; right foot carrying: 0.39, 0.61, 0.73 s).
- So the other foot must come down about 0.4 to 0.7 s after the first foot lifts. Earlier and the weight is still inside it; later and the weight has passed it.
- Li's own recording (Li's recorded walk, DataTool_7.txt, read by li_record_timing.py into tables/T9_li_record_timing.csv): step period 1.28 to 1.35 s (left foot 1.28 to 1.32 s, right foot 1.28 to 1.35 s); stance 0.75 to 0.87 s; swing after lift-off 0.43 to 0.57 s (left foot 0.43 to 0.51 s, right foot 0.47 to 0.57 s). Each foot has two contact channels, foot and toe, and a foot is down while either reports contact. One channel alone reports 0.56 to 0.72 s of stance per step; that reading is not used. The estimate puts the weight 2.5 to 5.0 cm toward the next foot when it comes down; that foot spans 2 to 10 cm.
- Stance width changes the latest time, not the earliest (feet 8 cm wide, symmetric about the weight):

| Stance (distance between foot centers) | Other foot's near edge | Middle | Far edge |
|---|---|---|---|
| 10 cm | 0.39 s | 0.73 s | 0.88 s |
| 12 cm | 0.39 s | 0.61 s | 0.73 s |
| 14 cm | 0.39 s | 0.55 s | 0.66 s |
| 16 cm | 0.39 s | 0.52 s | 0.61 s |
| 18 cm | 0.39 s | 0.50 s | 0.58 s |
| 20 cm | 0.39 s | 0.48 s | 0.55 s |
| 24 cm | 0.39 s | 0.46 s | 0.52 s |
| 28 cm | 0.39 s | 0.45 s | 0.50 s |
| 32 cm | 0.39 s | 0.44 s | 0.48 s |

- This is an estimate for a rigid body tipping about a foot edge from rest, not a simulation.

## 8. One leg, and gait

One-leg support in the fore-aft plane (the other leg lifted with its hip 8 degrees and knee 30 degrees off their zero settings; grid steps: ankle reading 0.5, trunk pitch 2.5 degrees):

- Admissible postures: 190 of 9610.
- Leg within 3.1 degrees of vertical (hip ahead of the ankle), trunk pitched -17.5 to 20.0 degrees, stance knee bent (readings) 0.0 to 5.0 degrees, weight 0.5 to 5.2 cm ahead of the ankle axis.
- Best margins in that set (trunk -12.5 degrees, leg 0.6 degrees): hip 2.2 of 23.2 N m, knee 9.2 of 44.6 N m, ankle 6.7 of 34.6 N m.
- In the reference two-foot posture with the weight on one foot: every joint holds; the ankle needs 10.2 N m and has 34.4 N m.
- In three dimensions one-leg support is not possible without something holding the trunk sideways (Section 7).

Two feet apart along the line of walking (both feet flat, every joint inside its range, trunk pitch and knees free):

The weight can be shared between the two feet in many ways. A posture holds when at least one sampled sharing keeps each foot's pressing point inside its sole and every joint within its muscle torque. Trunk pitch, knee flexion and hip flexion are measured degrees, forward flexion positive; the knee reads 9.1 degrees more than its joint reading.

| Feet apart | Weight over the soles | Hold | Rear knee flexion | Front knee flexion | Rear hip flexion | Front hip flexion | Trunk pitch | Tightest available over needed |
|---|---|---|---|---|---|---|---|---|
| 0 cm | 13 | 13 | 9.1 to 14.1 | 9.1 to 14.1 | -10.9 to 19.1 | -10.9 to 19.1 | -15.0 to 15.0 | 5.31 |
| 5 cm | 14 | 14 | 9.1 to 14.1 | 11.0 to 13.1 | -13.4 to 16.6 | -10.6 to 20.9 | -20.0 to 15.0 | 4.75 |
| 10 cm | 0 | 0 | none | none | none | none | none | none |

- From 10 cm on, no posture on the grid keeps every joint inside its range with the weight over the soles.
- Holds up to 5 cm between the feet (grid steps: 5 cm, 5 degrees of trunk pitch, 5 degrees of knee flexion, 2.5 degrees of ankle angle). At that separation the posture with the largest torque margin has trunk pitch 10.0 degrees, knee flexion 14.1 degrees (rear leg) and 13.1 degrees (front leg), hip flexion 16.6 and 19.4 degrees, and 43 percent of the weight on the rear foot. Its tightest joint is the rear knee (9.4 of 44.7 N m, extension).
- Feet together on the same grid: of 324 postures, 267 keep every joint inside its range, 13 of those put the weight over the soles, and 13 of those hold.
- Holds under every sampled load sharing up to 5 cm between the feet.
- Not covered: a foot on its toes or heel only, a foot not level.

Holding the swinging leg against gravity (left leg carries the body):

| Swing hip flexion | Swing knee flexion | Hip torque needed (N m) | Hip available (N m) | Knee needed (N m) | Knee available (N m) | Inside joint limits |
|---|---|---|---|---|---|---|
| -1.4 | 11.1 | 1.2 | 57.1 | 0.6 | 43.7 | yes |
| -1.4 | 39.1 | 3.7 | 57.1 | 3.1 | 58.8 | yes |
| -1.4 | 67.1 | 5.5 | 57.1 | 4.9 | 0.0 | yes |
| 5.6 | 11.1 | 1.3 | 69.0 | 0.0 | 44.7 | yes |
| 5.6 | 39.1 | 1.3 | 81.0 | 2.5 | 58.8 | yes |
| 5.6 | 67.1 | 3.2 | 81.0 | 4.5 | 0.0 | yes |
| 12.6 | 11.1 | 3.8 | 62.7 | 0.7 | 44.7 | yes |
| 12.6 | 39.1 | 1.2 | 62.7 | 1.9 | 58.8 | yes |
| 12.6 | 67.1 | 1.0 | 95.7 | 4.1 | 0.0 | yes |

Li's replay (`DataTool_7.txt`): 6.38 m of travel in 10.0 s, 0.67 m/s over 2 to 8 s; trunk height 0.953 to 0.972 m. Step timing is read from the same file by `li_record_timing.py` (`tables\T9_li_record_timing.csv`).

## 9. Limits of this analysis

- Static only. It says whether the muscles can hold a posture, not whether the controller can find or keep it.
- All torque figures use Li's own muscle settings. The walker project's settings and the MuJoCo port give other values (Section 10).
- The sideways timing is a rigid-body estimate from rest. A step that starts with sideways velocity, and the impact at touchdown, are not computed.
- Feet apart is judged with both feet flat and level and the trunk free to pitch from -30 to +30 degrees. A foot on its toes or heel only is not covered.
- The weight sharing between the feet is sampled at five points of each sole.
- One-leg support is judged in the fore-aft plane; sideways it fails for every posture.
- Posture families and their steps are listed above; narrower families between grid points are not resolved.
- The body model is the one named under body_xml in results.json; its conversion is the responsibility of the builder, not of this analysis.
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

- Evaluated at the reference posture of Section 5 with the walker project's settings. Two feet: hip 1.4 of 80.0 N m (extension), knee 5.1 of 44.7 N m (extension), ankle 5.0 of 19.0 N m (plantarflexion). Every joint is within its torque..
- Standing needs the back ankle muscle. On that path Li's project has a 1000 N ceiling and the walker project 500 N.
- Three muscle models on the same body at the reference posture. Needed: hip 1.4, knee 5.1, ankle 5.0 N m.

| Muscle model | Hip available | Knee available | Ankle available | Holds the posture |
|---|---|---|---|---|
| Li's settings, AnimatLab's equation | 80.0 | 44.7 | 34.4 | yes |
| Walker project's settings, AnimatLab's equation | 80.0 left, 48.1 right | 44.7 | 19.0 | yes |
| MuJoCo port as built | not measured in this run | not measured in this run | not measured in this run | (this model has no MuJoCo muscles) |

- Boxes. AnimatLab's box tags map Length to x, Width to z, and Height to y. The port read Width as y and Height as z, so the thigh and
  shin boxes are 42 cm bars along the hinge axis that overlap between the legs (the known 3.4 kN wedging, knob `legcoll`), and the
  toe contact pad is an upright blade. The thigh and shin rotational inertia about the swing axis is 35 to 36 times smaller than the
  boxes in Li's project give (`probe_boxes.py`).
- Ankle axes of the model of this run: left -6.0 cm, right 6.0 cm from the midline (port file: left 2.7 cm, right 9.3 cm).

## Files

`li_statics.py` (this analysis), `compare_aproj.py`, `probe_muscle_law.py`, `probe_boxes.py`, `inspect_replay2.py`,
`aproj_compare.json`, `results.json`, `tables\T*.csv`, `animatlab_source_reference\`.
