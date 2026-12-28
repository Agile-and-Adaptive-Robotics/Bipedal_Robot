# Pattern formation inputs to Ia inhibitory interneurons

**The blue connections in panel B show descending PF input to the Ia inhibitory interneurons.** The revised [W2Lvar](../Connectomes/W2Lvar/W2Lvar_B.pdf) and [BiW2Lvar+](../Connectomes/BiW2Lvar+/BiW2Lvar+_B.pdf) drawings restore two connections each. In W2Lvar, the left knee flexor pattern formation (PF) neuron excites the Ia inhibitory interneurons for both vastus medialis and the short head of biceps femoris. In the BiW2Lvar+ pelvic-lift model, that same PF neuron excites the Ia inhibitory interneurons for both rectus femoris and semimembranosus. The two biarticular PF neurons drive their respective motor neurons (MNs). In [W2L](../Connectomes/W2L/W2L_B.pdf), each Ia interneuron receives excitation from its own phase of the PF pair.

The [six highlighted synapses](panel_B_inputs.csv) include source row numbers, cell identifiers, and the antagonist MN inhibited by the receiving interneuron. The conductance in the PF column belongs to the excitatory synapse. The second synapse has its own inhibitory conductance. The isolated knee and elbow reflex demos have no PF neurons. The interventions in those demos act on circuits driven by tonic inputs and sensory signals.

The PF synapse excites the interneuron. The interneuron inhibits an antagonist MN. Each PF input found here has a maximum conductance of 0.5 µS. The direction of synaptic current depends on the reversal potential and the receiving neuron's voltage.

| Saved circuit | Ia inhibitory interneurons | Direct PF inputs to those interneurons | Interneuron → MN inhibition | Direct Ia afferent → MN inhibition |
|---|---:|---:|---:|---:|
| Bilateral SNS on the Li walker (W2L) | 12 | 12 | 12 | 0 |
| W2Lvar, fit D | 92 | 92 | 436 | 0 |
| s3k, fit D | 0 | 0 | 0 | 436 |
| syn6, fit D | 92 | 0 | 436 | 0 |
| BiW2Lvar+, pelvic lift | 92 | 92 | 436 | 0 |
| robot2372, reduced lift | 0 | 0 | 0 | 172 |
| AARL biped model, Y7 | 0 | 0 | 0 | 172 |
| Native W2L108 | 12 | 12 | 12 | 0 |
| Native Rat134 | 16 | 14 | 16 | 0 |
| BiW2Lvar+, fit D | 92 | 92 | 88 | 0 |

Counts cover both sides and exclude zero conductance. They describe the wiring. Only the archived voltage and input records below support statements about activation. The human-model fit D used prescribed sensory signals. The Chapter 6 drawing of BiW2Lvar+ uses the pelvic-lift configuration.

## How to read the exceptions

- **W2L and W2L108.** Names ending in `Ia IN` identify the input afferent. Names ending in `Ia` identify the interneuron that inhibits the antagonist MN. Its descending input comes from the PF neuron for the same phase. The knee PF pair also drives the ankle interneurons. [Panel B](../Connectomes/W2L/W2L_B.pdf) shows the two left knee pathways in the bilateral SNS on the Li walker. [The model history](W2L_HISTORY.md) identifies the source of the +8 mV reversal, traces both sides of the circuit, and separates the two ground tests.
- **W2Lvar.** The [network definition](file:///D:/Users/Ben%20Bolen/ControllerTraining_20261104/four_muscle_refit/w2lvar/source_snapshot/build_network_w2lvar.py#L558) assigns 46 inputs to hip flexor PF and 46 to knee flexor PF. This explains the common input to both sides of the antagonist pair.
- **BiW2Lvar+.** The [biarticular routing rule](file:///D:/Users/Ben%20Bolen/ControllerTraining_20261104/four_muscle_refit/hunt/source_snapshot/functional_gait2392/network.py#L94) modifies the W2Lvar design. The export has 40 hip flexor, 46 knee flexor, and six additional PF inputs for sartorius, tensor fasciae latae, and gracilis. The pelvic configuration retains the full reciprocal pathway. Fit D sets 348 of 436 inhibitory outputs to zero. Only 32 Ia interneurons retain a nonzero direct MN target in D.
- **syn6.** The [optional connection](file:///D:/Users/Ben%20Bolen/ControllerTraining_20261104/four_muscle_refit/syn6/source_snapshot/build_network_syn6.py#L692) requires a positive `iain_pf_gate`. Its saved value is zero. Ia afferents still excite the Ia inhibitory interneurons. No PF synapse is present to these interneurons.
- **s3k and the robot models.** These configurations use direct antagonist inhibition. The [robot2372 simulation](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/robotbody_curriculum.py#L324) drives Ia from positive lengthening speed. Both robot input lists have 54 Ia channels. In the [Y7 simulation](file:///C:/Users/Ben%20Bolen/Dissertation_Handoff/Advisor_Scoring/Dec11_CAD_Stepping/y7/cad_physical_allocator.py#L71), the imposed motor current cancels the net background synaptic current, including the reciprocal term. A wire in that circuit alone cannot establish a change in muscle activation.
- **Rat134.** Fourteen Ia inhibitory interneurons receive direct PF input. Two left biarticular interneurons receive combined hip and knee input via `LH_BFP IN EXT` and `LF_RF IN EXT` (source spelling). Their outgoing synapses excite the respective Ia interneurons. Counting these as two additional direct joint PF inputs would skip an intervening cell. Each of the 16 main muscle afferents has a nonzero Ia adapter. Six additional prototype adapters for HE and Biar 1 all read Ia, including destinations labelled Ib or Ii. The enabled `RH_TA-FLX II` adapter has zero coefficients and both output limits are zero.

## Why the PF synapse uses +8 mV

**The change of voltage reference explains the 0 to +5 mV activation interval. The +8 mV reversal was a separate design choice.** In [Deng et al. (2022), Table A2](file:///C:/Users/Ben%20Bolen/Downloads/biomimetics-07-00226-with-cover.pdf#page=17) and [W2L108](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer.asim#L250), PF input to the Ia interneuron starts at −60 mV, reaches full conductance at −55 mV, and reverses at −40 mV. Both neurons rest at −60 mV in W2L108. Subtracting that resting potential gives 0, +5, and **+20 mV**, respectively.

The [SNS model](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/w2l_cpg/build_w2l_net.py#L94) sets rest to zero and inherits the [spinal controller's +8 mV excitatory reversal](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/build_network.py#L152) to limit excitation. With PF fully active and the Ia interneuron held at rest, the same 0.5 µS conductance would pass **10 nA** in W2L108 and **4 nA** in the SNS. These are calculated currents at a specified voltage. The ground optimization left this connection unchanged. The correction to the crossed rhythm-generator connections concerned a different pair of synapses.

## What the saved signals establish

[The bilateral SNS recording](file:///D:/temp/dec14_review/crossed/runs/long_plane_thresh_3_08.npz) contains all cell voltages and 12 nonzero Ia input histories. From 2 to 30 s each of the 12 PF inputs produced positive current at some point. The left knee PF inputs peaked at **3.178 nA** into the extensor Ia interneuron and **3.073 nA** into the flexor Ia interneuron. With voltages in mV, the reconstructed current in nA is `0.5 × min(1, max(0, V_PF / 5)) × (8 − V_IaIN)`.

The extensor Ia interneuron in turn inhibited the flexor MN. Its most negative current was **−0.265 nA**. The flexor Ia interneuron inhibited the extensor MN, reaching **−0.299 nA**. Both inhibitory synapses used a fitted conductance of 0.1673 µS and a reversal of −5 mV. The [bilateral comparison](W2L_HISTORY.md) gives the right knee, the corresponding W2L108 values, and the limits of these measurements.

In [the four fit D records](file:///D:/Users/Ben%20Bolen/ControllerTraining_20261104/four_muscle_refit/), all 92 Ia input signals per model have nonzero amplitude when reconstructed from the saved velocity data and the [input calculation](file:///D:/Users/Ben%20Bolen/ControllerTraining_20261104/four_muscle_refit/w2lvar/archived_output_method/replay_adapter.py#L57). After the first two 1.233 s reference cycles all four W2Lvar PF sources reached the activation range. Both tensor fasciae latae PF sources in BiW2Lvar+ D stayed below 0 mV, leaving 90 of 92 PF projections able to conduct during the analysis interval. The save omits the receiving Ia interneuron voltages, so these records alone cannot give the corresponding synaptic currents.

## Reproduce the audit

From this folder run `& D:\Anaconda\envs\myo\python.exe -B .\audit.py` in PowerShell. The [script](audit.py) reads the saved files without launching the simulation or editor. The [summary](summary.csv), [previous drawings](before.csv), [current drawings](figure_B.csv), [individual PF projections](pf_to_ia.csv), [Ia input peaks](input_peaks.csv), [native adapters](native_adapters.csv), and [source hashes](source_hashes.json) are next to it. Blank fields indicate unavailable values. The BiW2Lvar+ pelvic-lift table lacks the voltage limits needed to reconstruct current.

For the two W2L trials, run `& D:\Anaconda\envs\myo\python.exe -B .\verify_w2l.py`. The [verification script](verify_w2l.py) reads the recorded voltages and model definitions and writes [W2L_pathways.csv](W2L_pathways.csv). The file covers 108 selected connections in W2L108 and 100 in the SNS. Those counts happen to equal the numbers of neurons. The complete circuits have 216 and 208 synapses, respectively.
