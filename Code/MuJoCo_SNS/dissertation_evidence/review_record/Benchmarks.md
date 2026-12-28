# Timing evidence and instructions for the two muscle tests

[Return to the review](ZCODE_HANDOFF.md) · [Table 6.4 source values](../../Dec14_Review/Chapter6_Final/Research/timing/timing.csv) · [Knee test script](test_thelen.py)

## Timing comparisons for Chapter 6 and Appendix E

Use **elapsed time for the reference divided by elapsed time for the modified simulation**. Only the two time columns carry units. Label the final column **Relative speed**. A value of 6.817× means 6.817 times the baseline speed for the same task. A value of 0.489× means the task took about twice as long. Appendix E also gives compliant time divided by rigid time. That is a cost ratio, the reciprocal of relative speed. Use consistent direction or label the different quantities explicitly.

The sparse calculation did more than omit unconnected pairs. It used Numba to compile the synaptic sums, preserved NumPy’s order of addition, reused working arrays, and directly indexed inputs and outputs where each mapped to one neuron. The compact version further reused state arrays and restricted expensive ionic current calculations to active channels. Inactive gate states still advanced. See the [sparse calculation](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/w2l_cpg/sparse_pairwise_eval.py), [input and output maps](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/w2l_cpg/preallocated_exact_eval.py), and [compact calculation](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/w2l_cpg/compact_pairwise_eval.py). The C++ S-function in Appendix E connects MuJoCo to Simulink. These comparisons did not isolate its cost. Rustuna selected parameters in separate searches.

**Table 6.4 now includes Stages 1, 3, and 4.** Appendix E separates the neural updates after initialization. The timing boundaries matter.

| Trial and change | Reference (s) | Modified (s) | Relative speed |
|---|---:|---:|---:|
| BiW2Lvar+ Stage 1, dense to sparse, entire process | 199.624 | 29.284 | 6.817× |
| Neural calls within that comparison | 179.079 | 9.780 | 18.312× |
| Stage 4, sparse to compact, simulation and scoring | 92.944 | 91.516 | 1.016× |
| Neural calls within that comparison | 16.907 | 16.179 | 1.045× |

The Stage 1 test used 1,025 neurons, 16 s of simulated time, and included startup, compilation, and output. All 45 saved numerical arrays agreed. See [dense timing](file:///D:/Users/Ben%20Bolen/NeuroCampaign_20261102_9h/timings/source_native_s1/RESULT.json), [sparse timing](file:///D:/Users/Ben%20Bolen/NeuroCampaign_20261102_9h/timings/source_baseline_s1/RESULT.json), and [the comparison record](file:///D:/GitHub/Bipedal_Robot/Documentation/Reports%20and%20Papers/Dissertation/Notes/revision_20261117/DEFENSE_EVIDENCE.md#L38). Despite its filename, source_baseline_s1 names the sparse case. The separate Stage 4 test used 1,033 neurons, 16 s, the original MuJoCo muscle equations, and a timer that excluded startup, setup, and final file writing. Its 62 arrays agreed across methods. [Numerical records](file:///D:/Users/Ben%20Bolen/NeuroAcceleration_20261104/results/VERIFIED_SUMMARY.json)

**Appendix E describes how the same code changes affected four SNSs.** Each cell is the median time in seconds for one block of 3,000 neural updates after 1,200 updates to compare states. Three blocks were timed per method. The first column of times refers to the earlier compiled implementation, called exact_fast in the [measurements](file:///D:/Users/Ben%20Bolen/NeuroAcceleration_20261104/results/VERIFIED_SUMMARY.json). The last column compares the two newest methods only.

| SNS | Earlier implementation (s) | Sparse (s) | Compact (s) | Sparse time / compact time |
|---|---:|---:|---:|---:|
| 1,033 neurons with center-of-mass feedback and Renshaw inhibition | 6.2996 | 0.8953 | 0.5551 | 1.613× |
| s3k | 0.7441 | 0.3539 | 0.3270 | 1.082× |
| W2Lvar | 4.1526 | 0.7815 | 0.5450 | 1.434× |
| syn6 | 2.3807 | 0.6648 | 0.4503 | 1.476× |

Other evidence that answers different questions follows.

- In the [8 s Stage 3 test with added balance feedback](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/hunt_training/BALANCE_RESULTS.md#L105), dense and sparse calculations took 131.266 and 19.478 s, or 6.739×. The neural portions took 118.075 and 6.594 s, or 17.907×. Recorded movement, commands, center of mass, and neural traces agreed exactly. Background processing load varied.
- Per neural step, the [earlier bilateral W2L design](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/reports_20261027_codex/benchmark_exact.json) took 145.760 and 102.293 µs, or 1.425×. The [Di Russo adaptation](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/reports_20261027_codex/dirusso_neural_benchmark.json) took 2,701.853 µs in Python and 6.026 µs with Numba, or 448.377×. These ratios apply to neural updates alone and to the implementations tested.
- [W2L108](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/virtual_walker_20261031/RESULT_20261104.md) completed 32 Rustuna trials in 130.59 s using a persistent process. A comparison with separate process startup for every trial was absent.

**Can the final three ratios be multiplied? No.** The tendon comparison timed a standing model with neural feedback. The two other measurements timed an isolated hinge under different loads. The stop test reached a limit. The passive joint test stayed away from the limit. Multiplication would require a sequence in which each modified case serves as the next reference for exactly the same task. For the combined cost, time the same model with all three options off and all three on, under the same duration, command, logging, initial state, and timer. Record whether the joint reaches its stop. Use alternating run order after warmup and give the median ratio from paired repetitions. A full eight-condition design can estimate interactions if needed. The existing trials give no combined ratio.

## Reproduce the two new comparisons

Both tests were run twice in separate processes on easteregg2 using OpenSim 4.4.1, MuJoCo 2.3.7, and Python 3.10.21. The [14 pairs of CSV files](../Editorial_Revision/Experiments/Repeatability.csv) match byte for byte. Save each new trial in a fresh directory. The commands below use the current D drive checkout. The source hashes are recorded in [versions.json](../Editorial_Revision/Experiments/trial1/versions.json) and [summary.json](../Editorial_Revision/Experiments/knee1/summary.json).

~~~powershell
$python = 'D:\Anaconda\envs\myo\python.exe'
$env:PATH = "D:\Anaconda\envs\myo\Library\bin;D:\Anaconda\envs\myo;$env:PATH"
$env:CONDA_PREFIX = 'D:\Anaconda\envs\myo'
$base = "$HOME\Dissertation_Handoff\Advisor_Scoring\Dec15_Revision\Editorial_Revision\Experiments"
$run = Join-Path $base (Get-Date -Format 'yyyyMMdd_HHmmss_fff')
& $python -B "$base\validate_length_torque.py" --out "$run\tendon"
if ($LASTEXITCODE -ne 0) { throw 'Inspect the tendon comparison' }
& $python -B "$base\test_thelen.py" knee --out "$run\knee"
if ($LASTEXITCODE -ne 0) { throw 'Inspect the knee comparison' }
Import-Csv "$run\tendon\summary.csv" | Format-Table case,activation,pennation_rad,step_ms,bound_hits,force_N_pct_range,torque_Nm_pct_range
Get-FileHash "$run\tendon\summary.csv","$base\trial1\summary.csv","$run\knee\knee.csv","$base\knee1\knee.csv"
~~~

### 1. Prescribed path length and dynamic joint torque

[Simulation](../Editorial_Revision/Experiments/validate_length_torque.py) · [Results](../Editorial_Revision/Experiments/trial1/summary.csv) · [Repeat](../Editorial_Revision/Experiments/trial2/summary.csv) · [Models and traces](../Editorial_Revision/Experiments/trial1/)

1. Use the same Thelen parameters in both implementations. Maximum isometric force is 1,000 N, optimal fiber length 100 mm, and tendon slack length 200 mm. Initialize at the OpenSim equilibrium for each case.
2. For the slider prescribe a 1 Hz sinusoid centered at 302 mm. Set its amplitude to 33 mm, giving 269–335 mm. The amplitude equals 33% of optimal fiber length. It is the total musculotendon path that moves through this range. The fiber length is a calculated output. The [original 2 mm trial](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/physics_fidelity/validate_thelen_dynamic.py) remains a separate reference.
3. For the hinge prescribe a 1 Hz sinusoid of amplitude 0.60 rad. The fixed attachment is 50 mm above the pivot. At zero rotation the moving attachment lies on the horizontal axis and the tendon measures 302 mm. Compute each model’s signed moment arm and torque with its own geometry.
4. Test activation and pennation pairs (0.05, 0 rad), (0.30, 0 rad), and (0.30, 0.30 rad). Repeat each one-second trial with 2 ms and 1 ms updates. Require finite results, inspect the number of fiber length bounds reached, and compare force and torque at common times. Normalize each RMSE by the OpenSim maximum minus minimum for that quantity in the same trial.
5. All 12 configurations completed with zero bound hits. At 2 ms, slider force RMSE was 0.109–0.220% of its range. Hinge torque RMSE was 0.141–0.183% of its range. Halving the step approximately halved the errors. These comparisons test the equations under prescribed motion.

### 2. Stationary knee geometry and torque

[Simulation](../Editorial_Revision/Experiments/test_thelen.py) · [456 observations](../Editorial_Revision/Experiments/knee1/knee.csv) · [Summary by muscle and activation](../Editorial_Revision/Experiments/knee1/summary.json) · [Repeat](../Editorial_Revision/Experiments/knee2/knee.csv) · [OpenSim log](../Editorial_Revision/Experiments/knee1/opensim.log)

Set both knees to each of 19 angles from −90° to 0° in 5° increments. Keep the other joint angles at zero. Use each vastus and the short head of biceps femoris on both sides at activations 0.05, 0.30, and 0.80. Compare the reference torque with the Python force calculation using OpenSim lengths and moment arms. Substitute converted geometry one component at a time, then combine the converted length and moment arm. Evaluate the signed torque errors across angles separately for each muscle, side, and activation.

With OpenSim geometry all 24 torque RMSEs were below 0.000001 N·m. At activation 0.80, vastus lateralis gave 4.88 N·m with only the converted moment arm and 4.96 N·m with both geometry changes. Changing the moment arm explains most of the error in that comparison. The knee results describe fixed postures. They do not establish dynamic gait performance.

OpenSim reported missing visualization meshes during setup and minimum fiber length in both semimembranosus muscles at some imposed poses. Neither semimembranosus was among the eight tested muscles. Do not extend this result to all 92 muscles. Times and log paths can differ when repeating the simulations. Compare the numerical CSV files.
