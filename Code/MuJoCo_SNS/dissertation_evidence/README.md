# Dissertation evidence retained during cleanup

This directory preserves selected data, parameters, diagrams, and source snapshots that previously lived outside the repository. No numerical results were changed or simulations rerun. The [manifest](manifest.csv) records the original location, destination, size, checksum, and retention reason for every file.

The experiment catalog and remaining large campaigns are in [SIMULATIONS.md](../../../Documentation/Project_Digests/dissertation_hygiene_20261216/SIMULATIONS.md). Four calibration families use the archived names w2lvar, hunt, s3k, and syn6. The hunt directory is the BiW2Lvar+ case.

## Run the two muscle comparisons

Use the established myo environment with OpenSim 4.4.1, MuJoCo 2.3.7, and the recorded implementation. The environment's Library/bin directory must be on PATH. Use a new output directory for each run. From the repository root in PowerShell, replace the Python path if running on another machine.

~~~powershell
$python = 'D:\Anaconda\envs\myo\python.exe'
$env:PATH = "D:\Anaconda\envs\myo\Library\bin;D:\Anaconda\envs\myo;$env:PATH"
$repo = (Get-Location).Path
$record = Join-Path $repo 'Code/MuJoCo_SNS/dissertation_evidence/muscle_validation'
$output = Join-Path $env:TEMP ('muscle_validation_' + (Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
& $python "$record/validate_length_torque.py" --spinal "$repo/Code/MuJoCo_SNS/spinal" --out "$output/tendon"
& $python "$record/test_thelen.py" knee --repo "$repo" --out "$output/knee"
~~~

The canonical data are in trial1 and knee1. Repeatability.csv preserves the hashes of both independent executions. The retained numerical implementation is in source_snapshot. Commands use the repository implementation, so compare its hash with the recorded versions before attributing a difference to numerical reproducibility.

Other archived snapshots may still refer to their original external model and input locations. Their large campaigns have not been deleted. Complete dependency relocation before using this collection as a portable package. The original figure generator also expects an adjacent src directory, which can be reconstructed from one of the preserved submission source ZIPs when regeneration is needed.
