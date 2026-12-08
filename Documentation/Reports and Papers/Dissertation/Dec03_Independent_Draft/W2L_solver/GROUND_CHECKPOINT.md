# Ground tests and complete circuit reductions

The full W2L port reduction is on pages 4 and 11. Page 10 eliminates the native Renshaw branch explicitly. Page 18 gives the corresponding equivalents for W2Lvar, s3k, and syn6. Pages 23–24 give the supported gait tests with the new settings. The original timing walkthrough is in [CHECKPOINT.md](CHECKPOINT.md). The current typesetting instructions are in [report_source/BUILD.md](report_source/BUILD.md).

## Saved experiments on easteregg2

The nine different recruitment settings per family were each tested once. Eight additional clean-process runs verified the three timing-only settings, the three first-pass choices, and the two replacements selected during refinement. In total, 35 coupled simulations produced recordings. Six independent neural-only runs checked the final recruitment settings. No historical control was rerun.

| Family | Per-run checkpoint and full recordings | Final selection | Final neural verification |
|---|---|---|---|
| W2Lvar | [Checkpoint](ground_tests/w2lvar/CHECKPOINT.md) | [earlier](ground_tests/w2lvar/earlier/metrics.json) | [Check](ground_tests/w2lvar/neural_check.json) |
| s3k | [Checkpoint](ground_tests/s3k/CHECKPOINT.md) | [earlier](ground_tests/s3k/earlier/metrics.json) | [Check](ground_tests/s3k/neural_check.json) |
| syn6 | [Checkpoint](ground_tests/syn6/CHECKPOINT.md) | [gain125](ground_tests/syn6/gain125/metrics.json) | [Check](ground_tests/syn6/neural_check.json) |

Each completed run directory contains recording.npz (controller and mechanics), foot.npz (single-counted contact forces in N), metrics.json, and run.log. Runs that stopped early retain their available arrays. The complete flag identifies failures. Both output directories named timing and each final setting have a corresponding _repeat directory. The physical loading detector uses the 2–13 s held command. It accepts adjacent upward crossings of 50 N spaced by 0.35–2.5 s. Count, median period, support fractions, and knee shape are reported separately. [Combined results](ground_tests/ground_summary.json)

## Run the calculations from the W2L_solver directory

Use the myo interpreter on easteregg2. The complete source ZIP next to the PDF typesets all pages without a new simulation. Archived numerical outputs accompany the scripts. New experiments should write to a fresh output directory. The original 35 trajectories occupy roughly 350 MB. For nine candidate runs at about 46 s each and two or three repeats per family, allow roughly nine minutes per family. The driver stops each ground trial at 16 simulated seconds, an instability, or 180 s wall time. Use the same machine, MuJoCo 2.3.7, and 2 ms model step.

~~~powershell
$myo = 'D:\Anaconda\envs\myo\python.exe'
$runOut = Join-Path $PWD 'recheck_ground'
$calcOut = Join-Path $PWD 'recheck_ports'
& $myo .\whole_network_ports.py --out $calcOut
& $myo .\motor_transfer.py --out $calcOut
foreach ($family in 'w2lvar','s3k','syn6') {
    & $myo .\family_ports.py $family --ground .\ground_tests --out $calcOut
}
~~~

To reproduce the ground selection and isolated neural checks, use the saved timing settings in results. Run all families before plotting the joint comparison.

~~~powershell
foreach ($family in 'w2lvar','s3k','syn6') {
    & $myo .\ground_test.py $family --results .\results --out $runOut
    if ($LASTEXITCODE) { throw "First search failed for $family" }
    & $myo .\ground_test.py $family --results .\results --out $runOut --refine
    if ($LASTEXITCODE) { throw "Refinement failed for $family" }
    & $myo .\check_final_rhythm.py $family --ground $runOut
    if ($LASTEXITCODE) { throw "Neural check failed for $family" }
}
& $myo .\ground_report.py --ground $runOut --figure-dir $runOut
~~~

The native model calculation uses independent baseline currents to hold a specified equilibrium. The delivered results include those currents, the exact terminal gains, and a numerical check of the linearization. The Gait2392 equivalents use the final recruitment and timing settings and a deliberately balanced 2.45 mV point. This point was internally unstable in all three variants. The port coefficients there describe a local linearization. The ground simulations start normally with their stage conditions.

The embedded solver ZIP contains the source, summary data, compact neural timing data, and per-run metrics. The large raw ground trajectories remain in the adjacent W2L_solver/ground_tests directory. [PDF comment dispositions](PDF_REVIEW.md)

