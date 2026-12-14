# Reflex demonstrations repaired with Di Russo's interneurons, 12 December 2026

Run on easteregg2 in MATLAB R2025a Update 1 with Simulink. Nothing was committed. The saved demonstrations that back the dissertation's current numbers were not modified; the repaired circuits live in new files.

## What was wrong

The knee and arm demonstrations had six cells: two motor neurons and, for each muscle, a Ia spindle cell and a Ib tendon-organ cell. The Ia cell inhibited the antagonist motor neuron directly. There were no interneurons and no type II spindle cell.

## What Di Russo's model does

Source: `Code\MuJoCo_SNS\spinal\replication\dirusso_connectome_draft.json` (her 2023 paper, with per-rule notes).
- Ia excites its own motor-neuron pool and a Ia interneuron, which inhibits the antagonist pool.
- Type II excites an excitatory interneuron to its own pool and an inhibitory interneuron to the antagonist pool.
- Ib acts through interneurons as well. Ben asked for the Ia interneuron and the two type II interneurons only, so Ib keeps its direct connection.
- Her gains come from an optimizer, so the paper gives no fixed weights.

## The repaired circuit (14 cells, 16 synapses)

Per side: the motor neuron, the Ia cell, the Ib cell (unchanged), plus a type II spindle cell, a Ia interneuron, a type II excitatory interneuron, and a type II inhibitory interneuron.
- Ia to own motor neuron: kept.
- Ia to Ia interneuron, Ia interneuron to antagonist motor neuron: replaces the direct inhibition. The old strength moves to the interneuron's synapse.
- Type II to type II excitatory interneuron to own motor neuron: new.
- Type II to type II inhibitory interneuron to antagonist motor neuron: new.
- Ib to own motor neuron: kept.

Design rules (mine; Ben has not ruled on them):
1. Knee, graded regime. Each interneuron is a matched relay of its afferent: at the resting point it holds the afferent's voltage and passes a small change with unit gain. Afferent and Ia interneuron at -44.5 mV; relay synapse 0.090909 uS; relay resting voltage -45.0057 mV. The relay passes 0.95 of a 5 mV step and about half of a 1 mV hyperpolarization.
2. Arm, switching regime. Its synapses open over 0.5 mV (-45.0 to -44.5 mV), so each afferent is silent or fully open. Each interneuron passes that state and reaches the window edge at the same afferent voltage (relay synapse 0.020225 uS).
3. Type II strengths equal the Ia strengths onto the same motor neuron. No source value exists; this is a choice.
4. The type II spindle is the library's Ia spindle without its velocity term (length only), built as a masked subsystem in each model. The block library itself was not changed.
5. Knee: the tonic current was re-solved so both motor neurons stay at -43.8 mV (12 percent activation): 4.097380 and 4.081730 nA.
6. Arm: the two tonic currents were left as they were, so the feedback-off trial is identical by construction.

## Results: knee (nine trials, same protocol as the dissertation)

| Quantity | Old circuit (6 cells) | Repaired circuit (14 cells) |
|---|---|---|
| Knee extension after the full Ia pulse | 0.936047 deg | 0.920738 deg |
| Time of that peak | 167.0 ms | 155.5 ms |
| Extensor motor-neuron voltage at pulse end | +0.298621 mV | +0.298631 mV |
| Flexor motor-neuron voltage at pulse end | -0.180233 mV | -0.158926 mV |
| Extensor force change at pulse end | 23.367 N | 23.492 N |
| Flexor force change at pulse end | -0.691 N | +0.121 N |
| Extension after the half pulse | 0.467660 deg | 0.461305 deg |
| Flexion after the torque pulse | 0.237655 deg | 0.238031 deg |
| Fiber elongation, first 50 ms of the torque pulse | 0.116351 mm | 0.116541 mm |
| Ia current rise, first 50 ms | 0.134497 nA | 0.134797 nA |
| All synapses off: Ia pulse | 0 deg | 0 deg |
| All synapses off: torque pulse | 0.485861 deg | 0.485863 deg |
| Change from halving the solver step | 0.000027 deg | 0.000030 deg |
| Control posture | 45.00000090 deg | 44.99999907 deg |

The old-circuit column reproduces the dissertation's numbers on this machine.

## Results: arm (cup load rising to 0.625 kg over 10 s)

| Quantity | Old circuit | Repaired circuit |
|---|---|---|
| Sag with feedback | 1.996535 deg | 1.922174 deg |
| Sag without feedback | 7.846413 deg | 7.846413 deg |
| Biceps force at 10 s, feedback on | 108.965 N | 109.298 N |
| Triceps force at 10 s, feedback on | 5.085 N | 36.727 N |
| Elbow angle at 0.2 s, feedback on | 2.366 deg | 2.024 deg |
| Elbow angle at 1.0 s, feedback on | -0.059 deg | -0.559 deg |

The elbow rocks during the trial, and the two circuits rock differently (largest angle difference 3.67 deg at some instant); the final sag is close. The triceps is active for longer in the first second because reciprocal inhibition now passes through a cell with a 17 ms time constant.

## Findings about the saved arm model (old and repaired)

- Each sensory synapse opens over half a millivolt, so each path passes when a muscle lengthens, not by how much.
- The Ib cells stay near -50 mV for the whole trial, five millivolts below their synapse window. Force feedback never opens in the arm model.
- An earlier statement of mine in this session, that the arm's feedback difference came mostly from fixed synaptic currents, was wrong and is withdrawn: the biceps and triceps spindles fire in alternating bursts.

## Files

New, in `Code\Matlab\SNS_Simscape\demos\`:
- `reflex_dirusso_network.m`: builds the 14-cell circuit from a saved six-cell model through the GUI's Build; verifies every exported weight.
- `add_type_ii_spindle.m`: the type II spindle block.
- `sns_build_biological_knee_in.m`, `reflex_in_voltages.m`, `reflex_equilibrium_state_in.m`, `run_gui_knee_trials_in.m`: knee.
- `sns_build_gui_arm_in.m`, `run_gui_arm_trials_in.m`: arm.
- `KneeReflexHuman_Interneurons.slx`, `ArmReflexGUI_Interneurons.slx`: the repaired models.

Unchanged: every earlier file and model.

To rerun, from the repository root in MATLAB:
```
d = fullfile(pwd,"Code","Matlab","SNS_Simscape"); addpath(d, fullfile(d,"demos"), fullfile(d,"gui"));
o = tempname; mkdir(o);
sns_build_biological_knee_in(fullfile(o,"knee")); run_gui_knee_trials_in(fullfile(o,"knee_trials"), "full");
sns_build_gui_arm_in(fullfile(o,"arm"));          run_gui_arm_trials_in(fullfile(o,"arm_trials"));
```

Trial outputs of this run: `D:\temp\zcode_pass_20261212\ml\baseline_knee`, `baseline_arm` (old circuits), `knee_in_full`, `arm_in` (repaired). Comparison scripts: `D:\temp\zcode_pass_20261212\tools\knee_compare.py`, `arm_compare.py`.

## Not done, for Ben to decide

1. Whether the repaired circuits become the demonstrations of record. The dissertation text and Figure of the six-cell circuit were not changed.
2. The three design rules above (relay design, type II strengths equal to Ia strengths, Ib left direct).
3. The pneumatic knee demonstration and the two spiking variants still have the six-cell circuit.
4. Final file names. The old models would be archived with a date if the new ones take the plain names.
5. The arm's force feedback never opens; the text that describes the arm result should say what the feedback is.
6. A new circuit figure with spindles and interneurons is a request for Codex (see the figure-request file).

## Run status

Run: baseline trials of both old models; build and all trials of both repaired models; repeated three times for the arm while the off state and the operating point were corrected. Not run: the pneumatic knee demonstration, the spiking variants, any MuJoCo simulation, any optimization.
