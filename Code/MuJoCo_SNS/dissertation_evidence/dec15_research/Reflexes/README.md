# Knee and elbow reflex experiments

The dissertation uses **three knee extensors** and the **15 s elbow test**. The knee model gives a separate motor neuron to vastus medialis, vastus lateralis, vastus intermedius, and the short head of biceps femoris. The elbow model applies the increasing load for 10 s, then records another 5 s at constant mass.

## Read the figures and measurements

| Model | Circuit and response | Measurements |
|---|---|---|
| Knee | [Circuit](SNS_GUI/knee_sns_gui.pdf) · [Stimulation](Study/knee/knee_reflex_responses.pdf) · [Individual muscles](Study/knee/three_vasti.pdf) · [Mechanical stretch](Study/knee/knee_mechanical_stretch.pdf) | [Muscle forces](Study/knee/individual_muscles.csv) · [Trials](Study/knee/metrics.csv) · [Synapses](Study/knee/synapses.csv) · [Integration steps](Study/knee/convergence.csv) |
| Elbow | [Circuit](SNS_GUI/arm_ii_sns_gui.pdf) · [Arm and angle](Study/elbow/elbow_response.pdf) | [Means and ranges](Study/elbow/elbow.csv) · [Angles](Study/elbow/angles.csv) · [Empty-cup controls](Study/elbow/startup.csv) |
| Earlier elbow comparison | [Six-neuron circuit](Study/spiking/pneumatic_arm_circuit.json) | [Nonspiking](Study/spiking/pneumatic_arm_comparison.json) · [Spiking sensory neurons](Study/spiking/pneumatic_spiking_arm.json) |

A 2 nA, 30 ms pulse to the extensor Ia neuron increased force at 30 ms by 16.49 N in vastus medialis, 20.99 N in vastus lateralis, and 16.46 N in vastus intermedius. Peak extension was 1.306° at 161.5 ms. Independent repeats reproduced 64 signals in three trials. In the [knee records](Study/knee/results.json), the half-amplitude test and the change from a 1 ms to a 0.5 ms maximum step missed the two historical criteria. All three step sizes yielded the same peak angle rounded to three decimal places.

The 14-neuron elbow circuit uses Ia, II, and Ib pathways. The final second spans 14 to 15 s. Mean downward rotation was 0.92° with all pathways active, 1.69° without group II, and 7.95° with all synapses disabled. The trial without Ib matched the intact trial across all nine recorded signals. The earlier spiking comparison used a six-neuron circuit with Ia and Ib inputs only and reported the position at 10 s.

## Open the drawings

Unpack the complete archive to a writable folder. Use MATLAB and Simulink, as tested in R2025a. In MATLAB open the extracted `Reflexes` folder and run the following commands.

```matlab
setup_reflexes
cd SNS_GUI
kneeView = open_reflex('knee');
elbowView = open_reflex('arm_ii');
```

[Setup](setup_reflexes.m) writes the path to the included model files into this copy of [the path file](SNS_GUI/SNS_Simscape_path.txt). Run it again after moving the folder. The included model files form a subset of the repository for these two experiments.

In the drawings, select a neuron or synapse to inspect its parameters. The [layout extension](SNS_GUI/ReflexCanvas.m) to the [MATLAB editor](SNS_GUI/native/gui/SNSGui.m) adds the physical signals and replaces the model build button with a figure export button. Saving edits to a drawing leaves the reference simulations intact. The full editor builds the neural blocks from the saved circuit. Each experiment uses separate code to connect those blocks to the mechanical model.

## Reproduce the simulations

After setup, start in the extracted `SNS_GUI` folder. Use a fresh MATLAB session for each command below. The [demonstration script](SNS_GUI/run_reflex_demo.m) creates a new output folder and returns its path.

```matlab
knee = run_reflex_demo('knee');
```

The [knee archive](SNS_GUI/knee_replay.zip) preserves the tested model and its original layouts. Use the circuit links above for the revised layouts. For the independent repeats, start in the new knee output folder in a fresh session and run `study('repeat')`. In another fresh session there, run `study('quarter')` for the smallest integration step. The study skips existing trials. Keep each new experiment in its own folder. The original study took about 91 s for 14 simulations, another 18 s for the three repeats, and 40 s for two finer-step trials, excluding model construction and MATLAB startup.

```matlab
elbow = run_reflex_demo('arm_hold');
```

The [elbow program](SNS_GUI/Reflex_tests/elbow_hold.m) runs four loading trials and two empty-cup controls. These took about 12 s total, excluding startup. Use `arm_hold` for the manuscript. The older `arm` and `arm_ii` simulation options stop at 10 s. The original log files describe earlier figure layouts.

## Verify the saved data without running MATLAB

From this folder run `python verify.py` with NumPy and SciPy installed. The [verification program](verify.py) reads the recorded responses, compares neuron and synapse definitions with the diagram exports, and verifies the archive against [its hashes](manifest.sha256). The path file is allowed to change during setup.

The [knee traces](Study/knee/traces.npz) contain the interval from 10 ms before to 2 s after the stimulus, sampled at 0.5 ms. A key such as `ia__F_VM` gives the change from the corresponding undisturbed simulation. The angle `th` is in radians, positive for flexion. Voltage is in mV, activation is a fraction, force is in N, moment is in N·m, fiber length is in m, and sensory current is in nA. Each simulation can regenerate its full knee record. The six elbow MAT files retain the original downward-positive angular coordinate. The displayed angle is positive upward in degrees. The [elbow plotting script](Study/elbow/plot.py) uses Matplotlib and the [original illustration](Study/elbow/arm.png) to generate the new two-panel figure in a separate folder.
