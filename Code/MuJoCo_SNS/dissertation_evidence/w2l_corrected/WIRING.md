# Corrected connection between left and right rhythm generators

**Yes. The extensor commissural interneuron now excites the opposite extensor interneuron, which inhibits that side’s flexor half-center.** In the 100-neuron network, two of 208 synapses changed their destination and reversal potential. The other 206 retained their endpoints, voltage windows, signs, and maximum conductances. In all four Stage 4 trials below, all 24 muscle feedback synapses into the rhythm generator (RG) and pattern formation (PF) layers carried current in the intended direction.

[Corrected connection list](synapses.csv) · [Cell names and roles](cells.csv) · [All 208 connections compared with the previous design](wiring_changes.csv) · [Source of the change](variant.py#L45)

## The actual path

HC means half-center, IN means interneuron, and CIN means commissural interneuron. Read the left-to-right path downward. The right-to-left path has the same signs and strengths. The plus and minus signs describe current direction near rest. All conductances are positive.

| Source | Destination | Effect | Maximum conductance (µS) | Reversal (mV) |
|---|---|---|---:|---:|
| Left extensor RG HC | Left extensor CIN | Excites | 1.000 | +8 |
| Left extensor CIN | **Right extensor RG IN** | **Excites** | **0.080** | **+8** |
| Right extensor RG IN | Right flexor RG HC | Inhibits | 4.000 | −5 |

The [previous 100-neuron design](../variant/synapses.csv) sent the middle connection directly to the opposite extensor HC, with a −5 mV reversal. This direct inhibitory projection is absent in the corrected network. The separate flexor CIN still inhibits the opposite flexor HC at 3.000 µS. Each side retains direct excitation between its own RG half-centers at 0.500 µS in each direction.

The earlier [96-neuron W2L model](../li/base.py#L16) already had the corrected three-link path under the cell name V3. The 100-neuron model adds its other sensory and contact changes independently. [Shinohara and colleagues, model description](D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/lit_shinohara2025.txt#L293) and [Table A.1](D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/lit_shinohara2025.txt#L1553) describe this sequence of signs and targets with their own parameters. The [Shevtsova connection table](D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/shevtsova_2026_fulltext.txt#L313) contains a different V3-E circuit, including a projection to the contralateral extensor HC.

## Separate the wiring change from the timing fit

The [four matched trials](baseline.py) reused the original settings for each corresponding stage. The [timing search](retime.py) then varied one common RG inactivation time constant over six candidates. The chosen value rose from **187 ms to 210 ms**. Inspection of each stored parameter set found no other change between paired trials. Stage 1 used its original motor circuit strengths, with PF→MN at 0.66998 µS and Ia interneuron→opposing MN at 0.400 µS. Stages 2 and 4 used the earlier fitted values of 0.70998 and 0.200 µS, respectively.

| Test | Matched settings | After timing fit | Active muscle feedback synapses into RG/PF in each trial | Active synapses, entire network |
|---|---|---|---:|---:|
| Stage 1, feedforward | [187 ms](runs/same_tune_3.json) | [210 ms](runs/fit_air.json) | 0/24 | 140/208 |
| Stage 2, suspended | [187 ms](runs/same_stage2.json) | [210 ms](runs/fit_stage2.json) | 18/24 | 170/208 |
| Stage 4, 50% bias force | [187 ms](runs/same_full.json) | [210 ms](runs/fit_full.json) | 24/24 | 208/208 |
| Stage 4, zero bias force | [187 ms](runs/same_zero_bias.json) | [210 ms](runs/fit_zero.json) | 24/24 | 208/208 |

Active means a nonzero current at least once between 2 and 8 s for the suspended trials and between 2 and 12 s on the ground. No current reversed its intended sign during those intervals. Stage 1 excludes muscle feedback. Stage 2 enables Ia and II. The six additional group Ib inputs to central INs become active on the ground. The zero bias condition still uses height and pitch control. These measurements verify transmission. They do not establish which connections are necessary for stepping.

## Check the signals that reached the cells in Stages 1, 2, and 4

For each side, hip flexor Ia and II inhibit the extensor IN. Ankle extensor Ib excites the same IN. Hip extensor II inhibits the flexor IN. Each projection uses 0.020 µS at RG and 0.080 µS at each of the two PF pairs. The [previous sensory audit](../variant/WIRING.md) explains the original node labels and physical sources.

The heel contact neuron excites an IN at 1.000 µS. The ankle extensor Ib signal also excites that cell at 0.080 µS. From there, a 0.080 µS synapse excites each extensor RG, hip PF, knee PF, hip MN, knee MN, and ankle MN on the same side. Another 0.080 µS synapse inhibits the opposite flexor RG. The only toe output excites the same-side plantar flexor motor neuron at 1.000 µS.

**Examples from the fitted 50% bias trial, 2–12 s**. Peak current denotes the signed value of greatest magnitude. The crossed extensor projection reached +0.483 nA in each direction. The downstream IN also receives local and sensory inputs, so its full current to the flexor HC cannot be attributed solely to the CIN.

| Source and destination | Peak current (nA) | Root-mean-square current (nA) |
|---|---:|---:|
| Left extensor CIN → right extensor RG IN | +0.48265 | 0.27463 |
| Left hip flexor Ia → left extensor RG IN | −0.02342 | 0.01571 |
| Left hip flexor II → left extensor RG IN | −0.04129 | 0.02965 |
| Left hip extensor II → left flexor RG IN | −0.03594 | 0.02325 |
| Left ankle extensor Ib → left extensor RG IN | +0.00792 | 0.00240 |
| Left heel → left heel/Ib IN | +1.32778 | 0.67238 |
| Left heel/Ib IN → right flexor RG HC | −0.24073 | 0.11213 |
| Left toe → left plantar flexor MN | +1.28701 | 0.55747 |

The [simulation script](run.py#L173) keeps rear-half contact on each main foot box and the heel pad for the heel input. The toe input receives the toe box and pad forces. In the fitted 50% bias trial, excluding anterior foot contact changed 235 left and 657 right heel inputs out of 5,000 recorded updates. Both toe input histories agreed with the scaled toe forces.

## Stage 5 changed 21 conductances shared across 62 synapses

With the corrected crossed connection and a 210 ms inactivation time constant, the [planar model](runs/plane5.json) and the [model with a compliant lateral guide](runs/fit_stage5.json) both reached the height cutoff after 1.682 s. The optimizer then varied maximum conductances with the same values on the left and right. The [planar trial](runs/long_plane_thresh_3_08.json) and [compliant guide trial](runs/long_free_thresh_3_08.json) ran for 30 s with the same revised conductances. Each [planar repeat](runs/long_plane_thresh_3_08.check) and [compliant guide repeat](runs/long_free_thresh_3_08.check) reproduced all 25 recorded arrays exactly.

The tables below give maximum conductances in µS. Each entry reads **before → after**. The first table accounts for 12 parameters. Each Ia strength applies to inhibition of the opposing motor neuron (MN). Each Ib strength applies to excitation of the MN for the same muscle. The knee PF pair drives the ankle as well as the knee.

| Joint | PF → extensor MN | PF → flexor MN | Ia IN → opposing MN | Ib → same muscle MN |
|---|---:|---:|---:|---:|
| Hip | 0.710 → 0.500 | 0.710 → 1.009 | 0.200 → 0.313 | 0.500 → 0.523 |
| Knee | 0.710 → 1.001 | 0.710 → 0.613 | 0.200 → 0.167 | 0.500 → 0.057 |
| Ankle | 0.710 → 0.507 | 0.710 → 0.725 | 0.200 → 0.490 | 0.500 → 0.288 |

The remaining nine parameters control ankle extensor force feedback and foot contact pathways. The heel/Ib IN both receives force feedback and distributes the heel signal.

| Source | Target | Maximum conductance (µS) |
|---|---|---:|
| Ankle extensor Ib | Extensor RG IN | 0.020 → 0.025 |
| Ankle extensor Ib | Extensor INs of both PF pairs | 0.080 → 0.011 |
| Ankle extensor Ib | Heel/Ib IN | 0.080 → 0.301 |
| Heel contact | Heel/Ib IN | 1.000 → 0.585 |
| Heel/Ib IN | Extensor RG HC | 0.080 → 0.126 |
| Heel/Ib IN | Hip and knee extensor PF HCs | 0.080 → 0.198 |
| Heel/Ib IN | Hip, knee, and ankle extensor MNs | 0.080 → 0.165 |
| Heel/Ib IN | Opposite flexor RG HC, inhibitory | 0.080 → 0.119 |
| Toe contact | Ankle plantar flexor MN | 1.000 → 0.545 |

All 208 synapses carried current during 2–30 s in both trials, including all 24 central sensory connections. No current reversed its intended sign. The extensor CIN projection remained at 0.080 µS with a peak current of +0.483 nA in both directions. The [individual synapses](wiring_fitted_changes.csv) and [shared parameters](wiring_fitted_settings.csv) give full precision. The latter also records the increase in test duration.

### Why the motor timing test can fail while the muscle produces tension

The [timing test](timing.py#L3) counts upward crossings of 2 mV. The [muscle input](plane.py#L163) varies continuously from −70 mV to −30 mV as the MN potential rises from 0 to 5 mV. For example, a 1.856 mV MN peak gives a stimulus of −55.15 mV. [Applied tension](D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/w2l_li/animatlab_muscle.py) also depends on muscle length, shortening or lengthening velocity, and prior tension. The peak tension need not coincide with peak MN potential.

The original timing criterion failed in both trials. These are the four extensor channels most affected by the 2 mV cutoff during 2–30 s. Each entry lists **MN range in mV / upward crossings / tension range in N**.

| Motor neuron | Sagittal plane | Compliant lateral guide |
|---|---|---|
| Left hip extensor | −0.429 to 1.856 / 0 / 0–320.8 | −0.431 to 1.857 / 0 / 0–317.9 |
| Right hip extensor | −0.413 to 2.008 / 19 / 0–343.4 | −0.408 to 2.006 / 17 / 0–337.8 |
| Left ankle plantar flexor | −0.731 to 1.911 / 0 / 0–250.0 | −0.726 to 2.101 / 1 / 0–311.7 |
| Right ankle plantar flexor | −0.739 to 2.119 / 19 / 0–318.4 | −0.723 to 1.992 / 0 / 0–274.7 |

See [all 12 motor channels](wiring_motor.csv) for each recording. The planar model constrains lateral motion, roll, and yaw. In the compliant guide trial, the recorded peak absolute lateral force was 32.84 N, with roll and yaw torques of 3.26 and 4.79 N·m. The torso guide applied zero vertical force, forward force, and pitch torque throughout both Stage 5 trials.

## How to verify these numbers

The [independent audit](audit_cross.py) reads saved recordings. It builds the expected connectivity from named roles and compares it to the compiled matrices, checks the exported synapses, and reconstructs all 30 muscle input currents from the mechanical records. For every pair of successive recorded states, it substitutes the recorded voltages, receptor currents, foot inputs, tonic drive, and inactivation gates into the discrete membrane equations. No new mechanical trial is required.

Across the 12 recordings, the reconstructed sensory currents and actuator stimuli agreed exactly. Across 71,670 recorded transitions of 100 neurons each, the largest absolute voltage residual was 1.14 × 10⁻¹⁵ mV. Reconstructing tension from recorded length and stimulus with the [muscle parameters](w2l_li_muscles.json) gave a largest absolute discrepancy of 3.41 × 10⁻¹³ N. These checks establish internal mathematical consistency. They do not provide a separate experimental validation of the sensory calibration.

[Recorded input ranges](wiring_inputs.csv) · [Currents for every synapse](wiring_currents.csv) · [Changed parameter values](wiring_fitted_settings.csv) · [Consistency checks](wiring_checks.json)

~~~powershell
& D:/Anaconda/envs/myo/python.exe -B audit_cross.py same_full same_zero_bias same_stage2 same_tune_3 fit_full fit_zero fit_stage2 fit_air fit_stage5 plane5 long_plane_thresh_3_08 long_free_thresh_3_08
~~~
