# The knee reflex in SNSGui and Simulink

**Type II feedback reduced the remaining flexion after a brief knee load.** At 1 s, the knee remained 0.0715° farther into flexion than in the undisturbed trial. Holding both type II inputs at their resting values increased that difference to 0.1259°. The first peak changed by less than 0.0001°. The largest effect of type II feedback appeared during recovery.

The [sensory stimulation figure](knee_reflex_responses.pdf) follows the effect of each input from motor neuron (MN) voltage to muscle force and knee angle. The [mechanical stretch figure](knee_mechanical_stretch.pdf) shows how a change in fiber length reached the sensory neurons. The [full measurements](metrics.csv), [numerical tests](results.json), and [individual run times](CHECKPOINT.md) accompany the figures.

## What changed

The original knee example used six neurons with direct Ia and Ib connections. The repository also has a 14-neuron example with Ia interneurons and type II pathways. The revised model uses eight nonspiking neurons on each side of the antagonist pair. One muscle is the right vastus medialis (extensor) and the other is the short head of the right biceps femoris (flexor). The [circuit](reflex.json) and [synapse table](synapses.csv) list all 16 neurons and 22 synapses. Excitatory synapses reverse at 0 mV and inhibitory synapses at −72 mV.

The three pathways follow [Di Russo et al., Figure 4(a–c)](https://mitkof6.gitlab.io/personal-site/publications/jne2023/dirusso-jne-2023.pdf#page=7). Each direction in the table applies to both muscles.

| Sensory input | Connections to motor neurons | Other interneuron connections | Synapses across both muscles |
|---|---|---|---:|
| Ia | The Ia neuron excites its own MN and an inhibitory interneuron. The interneuron inhibits the opposing MN. | The two Ia interneurons inhibit one another. | 8 |
| II | The II neuron excites two interneurons. One excites its own MN and the other inhibits the opposing MN. | None | 8 |
| Ib | The Ib neuron excites an inhibitory interneuron that inhibits its own MN. | The two Ib interneurons inhibit one another. | 6 |

This experiment selects the first three pathways from a larger locomotor controller. It omits extensor Ib excitation, Renshaw cells, and locomotor drive. The existing Gait2392 sensory model retains both fiber length and signed velocity in Ia. Di Russo et al. assign the velocity-dependent response to Ia and the length response to II. This comparison concerns the synaptic pathways. The sensor equations, synaptic strengths, and body model differ from their human locomotion model.

## Isolated current pulses

At 20 s, a 2 nA current entered one sensory neuron for 30 ms. All three feedback pathways remained active. The current bypassed sensory transduction. Each value below subtracts the no-pulse control at the same time. The MN values are measured at pulse offset. The angle is the largest displacement within 1 s of pulse onset. The two muscles control one freely responding knee under a constant balancing moment.

| Stimulated neuron | Extensor MN change (mV) | Flexor MN change (mV) | Peak angle change | Time to peak (ms) |
|---|---:|---:|---:|---:|
| Extensor Ia | +0.317 | −0.157 | 0.995° extension | 167 |
| Extensor II | +0.280 | −0.160 | 0.864° extension | 169 |
| Extensor Ib | −0.232 | +0.008 | 0.116° flexion | 104 |
| Flexor Ia | −0.166 | +0.342 | 0.454° flexion | 125 |
| Extensor Ia, 1 nA | +0.159 | −0.082 | 0.497° extension | 163.5 |

**Force and activation changed differently.** At the end of the extensor Ia pulse, extensor activation increased by 3.05 percentage points and flexor activation decreased by 0.405 percentage points. Extensor force increased by 24.41 N. Flexor force first fell by up to 0.204 N. As the knee extended, the flexor lengthened and its force rose to 0.162 N above the control at pulse offset.

The [archived six-neuron result](prior_response.json) gave a 0.936° peak at 167 ms and MN changes of +0.299 and −0.180 mV. Several pathways changed together. The difference between those historical and revised pulse responses cannot isolate the contribution of type II input.

## Mechanical stretch and recovery

A 1 N·m flexion moment acted for 25 ms without a current pulse. By 50 ms, the extensor fibers had lengthened by 0.115 mm. Relative to control, Ia current peaked at +0.133 nA at 34.5 ms. Fiber length and II current peaked together at +0.147 mm and +0.00988 nA at 79 ms. The early increase in muscle force also raised Ib current by up to 0.297 nA. These are the outputs of the sensory equations before injection or clamping.

| Feedback condition | First flexion peak (°) | Time to peak (ms) | Flexion at 1 s (°) | Flexion at 15 s (°) |
|---|---:|---:|---:|---:|
| All pathways active | 0.23669 | 54.5 | 0.07147 | <0.00001 |
| Both II inputs held at 3 nA | 0.23677 | 54.5 | 0.12588 | 0.00030 |
| All synaptic conductances zero | 0.23899 | 55.0 | 0.19785 | 0.48586 |

The comparison at 1 s gives a 43.2% reduction relative to the fixed-II trial. The largest absolute difference between those two responses was 0.0592° at 1.525 s. With all synapses silent, the knee continued to move into flexion after the initial response. Each case has its own unperturbed control. The silenced circuit required 4.1 nA of tonic MN drive to preserve the initial activation.

## Comparison with human experiments

[Ghosh and Haggard (2014), Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3903356/) report 16.1 ± 2.1° of extension, peaking 401 ± 15.8 ms after a patellar tendon tap in relaxed participants (means ± SEM). Both the tap and extensor Ia stimulation extended the knee. The model produced a smaller, earlier peak. A prescribed current in one afferent bypasses the tendon tap, receptor response, and peripheral conduction. The model also starts with both muscles active. The mechanical test imposes a flexion moment about the joint and therefore tests a different disturbance. Neither stimulus reproduces the human tapping protocol. Human EMG onset, movement onset, and time to peak displacement are separate measurements.

[Hamm and Alexander (2010)](https://pubmed.ncbi.nlm.nih.gov/20434390/) observed stronger and more frequent inhibition of the hamstrings after femoral nerve stimulation than inhibition of the quadriceps after sciatic nerve stimulation. The model exhibits inhibition in both directions. Its similar antagonist MN responses to the two Ia pulses do not demonstrate that asymmetry. Recording an MN potential in millivolts differs from measuring muscle activity by EMG.

## Parameter choices

**No parameters were fitted to the literature or the response plots.** The inherited SNSGui circuit provided the MN conductances for excitation (0.009 µS), reciprocal inhibition (0.0075 µS), and Ib inhibition (0.010 µS). The II pathways use the same maximum conductances as the corresponding Ia pathways. The inhibitory synapses between like interneurons use 0.0075 µS. The new sensor-to-interneuron conductances follow a local voltage-gain calculation. These numerical choices belong to this demonstration.

The local calculation uses mV, µS, and nA. Each sensory synapse begins to activate 0.5 mV below the equilibrium sensory voltage and spans 10 mV. Each interneuron has a target potential of −44.5 mV at equilibrium. At this point the excitatory and opposing inhibitory synapses each conduct 5% of their maximum when present. For inhibitory conductance gᵢ (0 or 0.0075 µS), leak conductance 0.4 µS, and excitatory conductance gₑ, holding the opposite interneuron at its equilibrium voltage gives

    ∂V_IN / ∂V_sensory = (44.5 gₑ / 10) / [0.4 + 0.05(gₑ + gᵢ)].

A unit local slope requires gₑ = 10(0.4 + 0.05 gᵢ)/44. Balancing currents then gives V_rest = −44.5 − 0.05(44.5 gₑ − 27.5 gᵢ)/0.4. The model rounds the resulting leak potential to four decimals. The two sensory inputs to Ib interneurons start their activation ramps at different voltages because the muscles generate different equilibrium forces. The complete closed circuit can have a different gain.

The knee starts at 45° of flexion, with both muscles at 12% activation. A 3.27763 N·m flexion moment balances the net muscle moment, and 4.09583 nA enters each MN. The mapped Gait2392 paths and compliant tendons remain unchanged. Each MN has 2.5 nF capacitance, 0.5 µS leak conductance, and an output that increases from zero to one between −45 and −35 mV. The other neurons have 2 nF capacitance and 0.4 µS leak conductance. For normalized fiber stretch x = 0.5 + (current fiber length − equilibrium fiber length) / optimal fiber length, and fiber lengthening speed v in optimal lengths per second, the Ia current is 6x + 3v nA and the II current is 6x nA. The Ib current is 0.0200 nA/N times extensor force or 0.0222 nA/N times flexor force. The encoders limit their output to 0–10 nA before the test pulse.

## Reproduction

The simulation uses MATLAB R2025a Update 1, Simulink, the local SNS library, and the existing Gait2392 Thelen muscle equations. The single joint uses positive flexion in radians. The experiment uses the native variable-step ode15s solver with a 1 ms maximum step, relative tolerance 10⁻⁷, and absolute tolerance 10⁻⁹. It does not start MuJoCo or communicate with hardware.

Use an empty folder containing the files in the replay archive to avoid reusing previously saved trials. From that folder, run these commands in PowerShell. Each MATLAB invocation starts a new process.

    matlab -batch "study('full')"
    matlab -batch "study('repeat')"
    & D:\Anaconda\envs\myo\python.exe -B summarize.py
    & D:\Anaconda\envs\myo\python.exe -B plots.py

The replay files already contain the circuit and model components. The optional prepare.py imports the source files again from a Bipedal_Robot checkout. Use it only when intentionally rebuilding from the original repository. Supply the repository root as its single argument. Its sources are in Code/Matlab/SNS_Simscape, particularly demos/sns_build_biological_knee_in.m, demos/reflex_dirusso_network.m, the geometry data, and results/reflex_validation/biological_knee_circuit.json.

* build_reflex.m imports reflex.json through SNSGui. It verifies each exported neuron, source, destination, conductance, reversal, activation threshold, and voltage range before build_knee.m attaches the muscles and sensory encoders.
* study.m sets the initial neural state, simulates 35 s per condition, and saves each trial immediately in full or repeat. The scripts skip existing MAT files for interrupted runs. A change in parameters requires a clean folder.
* Each MAT file records 41 channels on a 0.5 ms grid and a separate time vector in seconds. The field signals names the columns of samples. Activation is a fraction, length is in meters, force is in newtons, voltage is in mV, and current is in nA. The input named tap is an external flexion moment in N·m. Discontinuities sampled exactly at a pulse boundary may store either one-sided value. The solver uses the specified onset and duration.
* summarize.py subtracts the corresponding control, verifies stimulus timing, signs, and convergence, and compares the sampled traces from both MATLAB processes. plots.py produces both vector figures and PNG previews.

The 14 simulations took 73.39 s in total. Three independent repeats took 17.76 s in total. These figures exclude MATLAB startup, the SNSGui build, and analysis. The control, extensor Ia pulse, and mechanical stretch repeated exactly on all 41 recorded channels. Halving the maximum solver step changed the Ia peak by 0.0000023° and the largest pointwise angle difference was 0.0000259° or less. Silencing all synapses eliminated the current-induced movement within 0.00001°. The build log records a missing optional sibling demos folder in this isolated copy of SNSGui. All required demo helpers reside in the working folder. The full build, property comparisons, and numerical tests completed.
