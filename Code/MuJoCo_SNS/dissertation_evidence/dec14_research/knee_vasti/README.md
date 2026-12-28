# Knee reflex with three vasti

**Vastus medialis, vastus lateralis, and vastus intermedius now extend the knee together.** A 2 nA pulse to the extensor Ia neuron for 30 ms increased activation by 2.995 percentage points in each vastus. The knee extended 1.306° relative to the undisturbed trial, reaching its peak 161.5 ms after pulse onset.

[Four-muscle circuit](knee_sns_gui.pdf) · [Individual muscle responses](three_vasti.pdf) · [Sensory stimulation](knee_reflex_responses.pdf) · [Mechanical stretch](knee_mechanical_stretch.pdf) · [Synapses](synapses.csv) · [Full measurements](metrics.csv)

## How the muscles contribute

All four Gait2392 muscles have their own motor neuron (MN), activation dynamics, path length, signed knee moment arm, muscle fibers, and compliant tendon. Each vastus MN has five inputs. The Ia sensory neuron and excitatory type II interneuron each have a maximum conductance of 0.009 µS. The flexor Ia and II inhibitory interneurons each contribute 0.0075 µS, and the extensor Ib inhibitory interneuron contributes 0.010 µS. The three MNs receive the same tonic current. Equal activation produces different forces because muscle and tendon parameters and paths differ. The short head of biceps femoris (BFSH) represents knee flexion. This one-joint model excludes muscles that span the hip and knee. Sitting alone would not eliminate rectus femoris activity during extension, as [Salzman et al.](https://pubmed.ncbi.nlm.nih.gov/8472454/) showed experimentally.

The first two numerical columns describe the undisturbed knee. Changes are relative to that control at the end of the 30 ms pulse. Extension moments are positive.

| Muscle | Force (N) | Moment (N·m) | Force change (N) | Moment change (N·m) |
|---|---:|---:|---:|---:|
| Vastus medialis | 151.10 | 6.071 | 16.49 | 0.668 |
| Vastus lateralis | 219.70 | 8.973 | 20.99 | 0.867 |
| Vastus intermedius | 161.11 | 6.679 | 16.46 | 0.687 |
| Biceps femoris, short head | 82.77 | −2.794 | 3.71 | −0.124 |

The [individual results](individual_muscles.csv) distinguish recruitment from force. BFSH activation fell by 0.400 percentage points during the pulse. Knee extension lengthened the flexor, and its force at 30 ms exceeded the undisturbed value. The mechanical model adds the four signed moments. At 45° flexion and 12% activation, a constant 18.92993 N·m external flexion moment balances the muscles. The earlier two-muscle test used 3.27763 N·m. This change in the load matters when comparing those responses.

## Sensory pathways

The circuit has 18 nonspiking neurons and 32 synapses. The Ia, II, and Ib pathways follow the functional organization in [Di Russo et al., Fig. 4(a–c)](https://mitkof6.gitlab.io/personal-site/publications/jne2023/dirusso-jne-2023.pdf#page=7). Each muscle has a spindle model and a Golgi tendon organ (GTO) model. Each spindle uses normalized fiber stretch and velocity for Ia and stretch for II. Each GTO uses tendon force for Ib. After applying the receptor limits to each muscle, the model averages the three Ia currents, the three II currents, and the three Ib currents separately. These three averages drive the extensor sensory neurons. This design preserves the scale of a single sensory channel. It does not resolve independent spinal feedback loops for individual vasti.

The muscle parameters and moment arms come from the [OpenSim extraction](gait2392_reflex_geometry.json). The extensor Ib input at rest now averages 3.54607 nA. The threshold of the synapse from that sensory neuron to the Ib interneuron moved from −44.94503 to −43.63483 mV to retain 5% activation at the new resting force. The other synaptic parameters remained as in the original pair. The resting moment, threshold, and tonic inputs were calculated from equilibrium. No parameters were fitted to the response traces.

| Stimulated neuron | Vastus MN change (mV) | BFSH MN change (mV) | Peak joint motion | Time to peak (ms) |
|---|---:|---:|---|---:|
| Extensor Ia | +0.307 | −0.152 | 1.306° extension | 161.5 |
| Extensor II | +0.278 | −0.157 | 1.164° extension | 166.0 |
| Extensor Ib | −0.232 | +0.008 | 0.135° flexion | 77.5 |
| Flexor Ia | −0.167 | +0.342 | 0.205° flexion | 138.5 |

The pulses entered one sensory neuron at a time, 20 s after initialization. MN changes are measured at 30 ms, and joint peaks are measured within 1 s. The aggregate figure reports mean MN voltage and activation across the three vasti and their summed force. For comparison, [Ghosh and Haggard, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3903356/) report 16.1 ± 2.1° forward displacement and a 401 ± 15.8 ms kinematic offset in relaxed participants after a patellar tendon tap. Injecting current into a sensory neuron bypasses mechanical excitation of the spindle and peripheral conduction. The simulated knee starts with active muscles. The experiment and simulation share the direction of motion, and their amplitudes and times differ substantially.

## Response to a mechanical disturbance

The 1 N·m flexion pulse lasted 25 ms. Each condition has its own no-pulse control. Fixing the two type II inputs at 3 nA preserves their resting currents while removing their responses to stretch.

| Condition | Initial peak flexion (°) | Flexion after 1 s (°) |
|---|---:|---:|
| All pathways | 0.111738 | 0.01791 |
| Fixed type II input | 0.111742 | 0.03309 |
| All synapses disabled | 0.112040 | 0.04810 |

Type II feedback reduced residual flexion at 1 s by 45.9% relative to the fixed-input trial. All three initial peaks occurred at 32.5 ms. With all synapses disabled, the 2 nA Ia pulse produced less than 0.00001° of movement relative to control.

## Verification and limits

The 14 trials used MATLAB R2025a, Simulink, and the variable-step ode15s solver. A fresh MATLAB process repeated the control, extensor Ia, and mechanical pulse trials exactly across all 64 recorded channels on the 0.5 ms reporting grid. Two additional trials tested a 0.25 ms maximum integration step. The 14 trials took 91.28 s, the three repeats took 17.63 s, and the two additional trials took 40.33 s, excluding startup, model construction, and analysis. [Trial record](CHECKPOINT.md) · [Numerical results](results.json) · [Step comparison](convergence.csv)

Two criteria from the earlier two-muscle demonstration merit attention.

* **Amplitude scaling.** Reducing the pulse from 2 nA to 1 nA reduced peak extension from 1.3061° to 0.6208°. The ratio was 47.53%, outside the earlier 49–51% criterion. The joint response did not scale proportionally within that tolerance.
* **Integration step.** Reducing the maximum step from 1 to 0.5 ms changed peak extension by 0.00000163°. The largest difference anywhere on the trace was 0.0000715° at 24 ms, exceeding the earlier 0.00003° criterion. Reducing the step from 0.5 to 0.25 ms reduced that difference to 0.0000164°. All three peaks occurred at 161.5 ms and rounded to 1.306°.

## Run it

Open the desktop shortcut **SNS-GUI Knee** for the editable diagram. In the SNS_GUI folder, run `run_reflex_demo('knee')` in a fresh MATLAB session to create a new directory with all 14 trials. The GUI drawing and Simulink simulation share the same verified circuit. Edits saved from the drawing do not overwrite the tested simulation.

Alternatively, extract the replay ZIP into a clean folder. From that folder in MATLAB use `study('full')`. In a new MATLAB process run `study('repeat')` and in another use `study('quarter')`. Each trial saves its own MAT file. The script skips completed trials. Start from a fresh folder after changing parameters. Each file contains time in seconds, a list of signals, and the samples matrix. Activation is a fraction, angle is in radians, force is in newtons, length is in meters, potential is in mV, current is in nA, and torque is in N·m.

Run the Python scripts separately with the myo environment. [summarize.py](summarize.py) writes the metrics and reports a nonzero exit for the two unmet historical criteria. [convergence.py](convergence.py) compares the three step sizes. [individual.py](individual.py) and [plots.py](plots.py) generate the figures. [prepare_vasti.py](prepare_vasti.py) is needed only to regenerate the circuit definition and geometry from the original pair and Gait2392. The archive includes the model inputs.
