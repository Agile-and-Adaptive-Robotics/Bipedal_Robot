# Corrected bilateral W2L on the Li walker

**Yes. The optimized controller sustained alternating steps for 30 s with only a sagittal constraint.** The trunk advanced 15.68 m during the measured 28 s at 0.560 m/s. It could move forward, backward, up, and down, and rotate in pitch. A second trial replaced the exact constraint with a compliant lateral guide and reached 0.493 m/s. Both trials had zero applied fore–aft force, vertical lift, and pitch torque from the guide.

**Changing the two crossed connections alone left the model falling backward.** Retiming restored the rhythm. Only the subsequent conductance search produced sustained progression under these conditions. The final parameters did not satisfy the original motor neuron timing test in every channel. The result supports a claim about stepping under lateral constraint. Three-dimensional balance remains untested.

[Compare the wiring](WIRING.md) · [FSA and neural timing](FSA.md) · [Foot and trunk measurements](SUPPORT.md) · [Open the connectomes](final/editor/README.md) · [Final parameters](final/settings.json)

![Before ground optimization, the sagittally constrained model drops 100 mm at 1.682 s. With 21 conductances fitted, the same model keeps stepping.](motion.gif)

Both animations use recorded joint positions from the same starting pose and drive, after retiming. The camera follows the trunk. The ground markings stay fixed. The left frame stops at the recorded failure. [Animation source](motion.py) · [Description](motion.alt.txt)

## What changed first

The test used the corrected [12-muscle Li mechanical model](w2l_li.xml), its [muscle data](w2l_li_muscles.json), and the bilateral W2L controller with 100 nonspiking neurons and 208 synapses. This is a research adaptation. The labels “earlier” and “corrected” below distinguish **two 100-neuron controllers on the same body**.

On each side, the extensor commissural interneuron now excites the opposite rhythm generator (RG) extensor interneuron, which inhibits its local flexor half-center. Previously it directly inhibited the opposite extensor half-center. The reversal changed from −5 to +8 mV, with maximum conductance fixed at 0.080 µS. The other 206 synapses and all 100 cells were unchanged. The [comparison script](baseline.py) checked the mechanical files and simulation code byte for byte. It copied each stage’s drive, initial settings, sensory gains, support, and any disturbance times from the [previous experiment](../variant/RESULTS.md) before any tuning.

![The two corrected commissural pathways with opposite extensor interneurons as targets](final/editor/Li_crossed_RG.svg)

| Measurement | Earlier, 187 ms | Wiring only, 187 ms | Corrected and retimed, 210 ms |
|---|---:|---:|---:|
| Stage 1 suspended, left flexor RG period (s) | 1.3160 | 1.2240 | 1.3165 |
| Stage 2 suspended with Ia and II, left flexor RG period (s) | 1.3160 | 1.2233 | 1.3155 |
| Stage 4 with zero constant lift, load onsets L/R | 8/8 | 8/9 | 8/8 |
| Stage 4 actual mean lift (% of weight) | 31.7 | 18.8 | 32.3 |
| Stage 4 forward displacement (m) | 5.164 | 6.828 | 5.033 |
| Stage 5 lateral guide only, time to 100 mm drop (s) | 1.590 | 1.578 | 1.682 |

For Stage 4 the table uses 2–12 s. A vertical spring and damper lifted the trunk as it sank, even with the constant force set to zero. Pitch correction also remained active. In Stage 5 the 100 mm stop is the **trunk height lost relative to its initial pose**. It is independent of initial foot clearance. In the final planar test the feet first carried load 14 and 24 ms after release. [Timing data](timing.csv) · [Support and failed trials](support_cases.csv) · [Complete measurements](ground_audit.csv)

Stage 3 uses a separate posture controller that bypasses the neural network. The [existing 20 s push test](../li/runs/push20.json) applies unchanged. The stages started from separate initial conditions. This experiment did not test a continuous transition from standing to stepping.

## From functional subnetworks to the ground test

The wiring change shortened the Stage 1 period by 7.0%. The [timing fit](retime.py) varied **one** parameter, the persistent sodium inactivation time constant shared by all four RG half-centers. Six trials tested 203–213 ms. The lowest timing error occurred at 210 ms. The [objective](timing.py) combined a 1.315 s cycle, 0.500 s from flexor to extensor onset, and half a cycle between sides. At both handoffs, the retimed pattern formation (PF) and motor neuron (MN) delays were within 4 ms of the previous Stage 1 means.

The functional subnetwork approach (FSA) evaluated both sides at the start and midpoint of flexion and extension. In 15 recorded conditions, **1,080 local transfer calculations** covered 720 RG or PF inputs to MNs and 360 commissural inputs to the opposite RG. The largest discrepancy between a reduction and the full linearized network was below 4 × 10⁻¹⁶ mV/mV at the tested frequencies, including the 2 ms implementation. This checks the algebra near each recorded state. The nonlinear simulations test the resulting motion. [Derivation and handoff data](FSA.md) · [Ground motor transfers](additional_transfer.csv) · [Ground commissural transfers](additional_crossed_transfer.csv)

At the original clock times the same right hip disturbance landed over 200 ms later in the corrected burst. The supplementary comparison aligned the −7.96 N·m, 60 ms pulse to 60 ms after right hip flexor MN onset. With the 210 ms timing fit, enabling Ia and II feedback reduced the combined right hip, knee, and ankle root mean square angle deviation from 0.2772° to 0.2452° over 1.314 s. The previous controller gave 0.2442° and 0.2342°. [Clock and phase comparisons](torque_validation.csv)

## Removing assistance

The original guide already applied **zero forward force**. Its vertical force and pitch torque could still keep the trunk upright. To isolate their contribution, tests first reduced those gains with the retimed controller unchanged. At 25% stiffness and damping, the trunk advanced 4.934 m in 10 scored seconds, but the guide still carried 3.9% of model weight on average. At 50%, repeated contacts inflated the counts to 17/18 while mean peak clearance fell below 5 mm on both sides. Removing pitch correction while retaining lift produced 0.110 m of backward motion. Pitch correction alone ended in a drop at 2.912 s.

The [exact sagittal model](plane.xml) allows two translations and one rotation of the trunk. It eliminates lateral translation, roll, and yaw kinematically. The [compliant guide](ground.xml) leaves those degrees of freedom in the model and uses lateral force and roll and yaw torques to correct them. Both versions failed at 1.682 s before ground optimization. After that comparison the optimizer worked directly at zero lift and zero pitch assistance. These were discrete trials, with no continuous reduction during a stride.

| Search or check | Adjustable quantities | Completed / attempted |
|---|---|---:|
| 8 s in the sagittal plane | 12 contact and force feedback strengths | 0 / 72 |
| 12 s in the sagittal plane | Same 12 plus six PF-to-MN and three Ia interneuron-to-MN strengths | 51 / 168 |
| 12 s with compliant guidance | Eight promising settings from the previous search | 3 / 8 |
| 12 s with added MN and joint range penalties | Same 21 strengths | 32 / 126 |
| 30 s in both types of guidance | Five finalists under each constraint | 9 / 10 |
| 12 s sensitivity tests in the sagittal plane | 44 settings changed individually by ±1% | 88 / 88 |

Completion means reaching the time limit. I also checked forward progress, strict alternation, stride timing, support, and clearance for the chosen pair. The 12-strength search failed within its budget. This comparison cannot identify a single necessary synapse.

The [optimizer](search.py) sampled bounded conductances on a logarithmic scale, using a Latin hypercube and perturbations around the initial values, then selected and varied the better candidates. The search favored continuous forward progression near 0.52 m/s, a 1.315 s stride, alternate loading every 0.6575 s, a stance fraction of 0.61, and small trunk pitch, flight time, and loading peaks. These were search objectives. The [second search](fine.py) added penalties for MN peaks below 2.08 mV and hip, knee, and ankle ranges below 20°, 25°, and 8°. A zero in the search column named neural means the timing detector lacked a complete set of MN onsets. It does not mean the RG stopped.

The final setting changed **21 bilateral maximum conductances affecting 62 synapses**. The drive, sensory conversion factors, activation thresholds, saturation levels, and reversal potentials stayed fixed during ground optimization. For example, heel/Ib interneuron input to extensor PF rose from 0.080 to 0.198 µS, its input to extensor RG rose from 0.080 to 0.126 µS, and hip extensor PF input to its MN fell from 0.710 to 0.500 µS. [All changes](wiring_fitted_settings.csv) · [Search bounds](bounds.json) · [Every trial](optimization.csv)

Four finalists completed 30 s in both conditions. The strongest candidate under the added voltage and range penalties dropped at 5.718 s with compliant guidance. Of the four that completed both conditions, **thresh_3_08** produced the lowest peak ground force in each. I chose it on that basis. Both 30 s trials influenced selection and therefore constitute a comparison across constraints, not independent validation.

## Ground performance with the same final settings

![The two constraint conditions permit forward motion with bounded pitch. The planar feet alternate load and clear the surface.](progress.png)

[Vector figure](progress.pdf) · [Plot source](progress.py) · [Description](progress_alt.txt)

| Measurement from 2 to 30 s | Sagittal plane | Compliant lateral guide |
|---|---:|---:|
| Forward distance (m) | 15.681 | 13.806 |
| Mean speed (m/s) | 0.560 | 0.493 |
| Alternating load onsets L/R | 21/22 | 21/22 |
| Complete same-foot strides L/R | 20/21 | 20/21 |
| Mean stride period L/R (s) | 1.313 / 1.313 | 1.314 / 1.318 |
| Mean peak foot clearance L/R (mm) | 27.8 / 30.9 | 28.3 / 26.9 |
| Estimated absolute slip per stride L/R (mm) | 10.2 / 11.8 | 13.0 / 12.6 |
| Double support (%) | 12.7 | 15.4 |
| Peak total vertical force / model weight | 2.21 | 1.72 |
| Applied guide force fore–aft / vertical (N) | 0 / 0 | 0 / 0 |
| Applied guide pitch torque (N·m) | 0 | 0 |
| Fresh-process repeat | Exact | Exact |

A landing requires upward passage through 5% of model weight after filtering the binary load indication. The two extra partial intervals at the recording boundaries explain why counts and complete strides differ. In the sagittal trial, the lowest peak clearances over complete strides were 22.7 mm left and 24.1 mm right. The raw force records never showed both feet unloaded in the scored interval. The peak total vertical force was 909 N for a model weight of 411 N. Compliant contacts allowed up to 8.1 mm of foot overlap with the surface, and the right ankle reached 1.79° beyond its modeled limit. In the compliant guide trial, peak lateral force was 32.84 N, and peak roll and yaw torques were 3.26 and 4.79 N·m. The exact plane still implies out-of-plane constraint reactions. [Contact audit and definitions](SUPPORT.md)

## Which timing criteria passed

Left and right flexor RG periods were 1.3158 and 1.3159 s in the sagittal trial, with 179.95° between sides. Hip and knee PF flexor periods were both 1.3157 s, with 178.84° between sides. **The original 2 mV MN onset criterion failed.** The left hip extensor and ankle plantar flexor MNs peaked at 1.856 and 1.911 mV. Their muscles still developed peak tensions of 321 and 250 N because the muscle command varies continuously with MN voltage above 0 mV. The two right counterparts each missed one onset in 20 intervals. The 2 mV level is an analysis rule for nonspiking neurons. I kept it unchanged. [RG and PF timing](final_phase.csv) · [All MN intervals](final_motor.csv) · [Voltages and muscle forces](wiring_motor.csv)

Putting the final ground gains back into the suspended model preserved the Stage 1 and 2 flexor RG periods at 1.3165 and 1.3155 s. All four hip and ankle extensor MNs stayed below 2 mV. With the same phase-aligned validation pulse, combined angle deviation was 0.2340° without Ia and II and 0.2354° with them. The earlier reduction in disturbance response did not carry over to this parameter set. [Transfer back to suspension](transfer_back.csv)

**All 88 sensitivity tests passed** the 12 s mechanical criteria. Each required completion, more than 50 mm forward travel in each sampled one-second interval, at least six strictly alternating load onsets per side, stride period root mean square error at most 0.10 s, and less than 5% time with neither foot loaded. All recorded 7 left and 8 right onsets, and mean speed ranged from 0.508 to 0.540 m/s. This tests individual changes near the chosen setting. Simultaneous changes and longer sensitivity trials remain untested. [Individual results](basin.csv) · [Test definitions](basin.py)

## Reproduction files

- Use [final/settings.json](final/settings.json) with [plane.py](plane.py) for the sagittal result. [Final circuit](final/synapses.csv) and [Connectome Block Editor files](final/editor/README.md) contain the optimized values. The top-level synapses.csv and selected.json preserve earlier comparisons.
- The [planar recording](runs/long_plane_thresh_3_08.npz) and [compliant guide recording](runs/long_free_thresh_3_08.npz) include every 2 ms state. The word “free” in the second filename refers to the free trunk joint. Lateral guidance remained active.
- [Thirty repeats](repeat_checks.csv) ran in 30 separate processes. All 750 arrays agreed exactly. [Trial index](trial_index.csv) and [optimizer index](optimization.csv) list recording hashes. The [472 search and sensitivity records](search/) include failed trials. The selected timing and three promoted search records also appear under [retained trials](runs/). Those copies are not extra trials.
- [Checkpoint](CHECKPOINT.md) · [Analysis and source hashes](source_hashes.json) · [Inventory checks](inventory.py) · [Verification script](verify.py) · [Static input backup](static_inputs/). The earlier duplicate verification request for fit_quarter stopped at its existing recording. Its original successful check is preserved. The script now skips verified names.
- The simulation used MuJoCo 2.3.7, implicitfast, and 2 ms updates on easteregg2. It stops on a 100 mm trunk drop, pitch exceeding 35°, a numerical warning or nonfinite state, or the time limit. A failed trial contributes no successful steps. The final 30 s recordings cost 8.83 and 7.83 s of wall time. The [replay script](replay.py) selects the recorded constraint, writes into a new directory, and compares all arrays. It uses the local repository and static inputs listed in the hashes. The static backup mirrors the original folder layout.

~~~powershell
Set-Location -LiteralPath "$HOME/Dissertation_Handoff/Advisor_Scoring/Dec14_Review/crossed"
& D:/Anaconda/envs/myo/python.exe -B replay.py long_plane_thresh_3_08
& D:/Anaconda/envs/myo/python.exe -B replay.py long_free_thresh_3_08
~~~
