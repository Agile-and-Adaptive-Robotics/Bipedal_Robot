# W2L functional subnetwork worked example

The ten-page PDF beside this directory derives the native W2L, W2Lvar, s3k, and syn6 transfers and reports the bounded timing experiments. Its ZIP attachment contains the solver directory as it stood when the PDF was published. This on-disk checkpoint includes the updated PowerShell commands. The sources for typesetting are under report_source. Measurements were made on easteregg2 with the myo environment and the Bipedal_Robot checkout at e8bf7bdd8717bbfe2577f642bf8bfae2771f51b9.

## Results

- Native W2L. Read results/W2L_nominal.json for the calcium-gated right RG-to-PF-to-MN transfer and events in the archived native ground baseline. Read results/W2L_feedback.json for the local PF–Ia feedback calculation.
- All three fitted Gait2392 configurations. Read results/verified_solutions.json for period, phase, fresh-process checks, the fitted small-signal matrices, and their poles. Each final configuration has an original and repeat NPZ containing time and the right RG, PF, and MN voltages. JSONs with the same stems give every detected onset. Raw run records label the local transfer as a nominal-path calculation. The fitted-path calculation with the new capacitance and edge strength is in verified_solutions.json.
- All completed tests, including failed brackets, were saved individually. The 12 s screen used 0.85, 1.00, and 1.15 times the saved RG slow time constant. Searches then used 24 s tests. Timing gates, bounds, and tuned parameter counts are on pages 6–7. Gait2392 used a 2 ms step. The W2L port retains its 0.2 ms neural substep per 2 ms physics step.
- The historical supported ground trials and muscle recruitment fit were read from disk. The new fitted Gait2392 settings were measured without attached mechanics. No whole-gait orbital multipliers were estimated.

## Reproduce one calculation

Paste the whole block into any PowerShell window on easteregg2. It changes to the solver directory, saves the new files under `recheck`, and prints a timing table for the archived W2L ground trial and the 24-second W2Lvar neural simulation. PF onset is the percentage of the right flexor RG cycle elapsed when the corresponding PF channel turns on.

~~~powershell
Set-Location -LiteralPath 'C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec03_Independent_Draft\W2L_solver' -ErrorAction Stop
$myo = 'D:\Anaconda\envs\myo\python.exe'
$repo = 'D:\GitHub\Bipedal_Robot'
$out = Join-Path $PWD 'recheck'
& $myo .\solve_networks.py W2L --repo $repo --out $out
if ($LASTEXITCODE -ne 0) { throw 'W2L calculation failed.' }
& $myo .\feedback_example.py --repo $repo --out $out
if ($LASTEXITCODE -ne 0) { throw 'W2L feedback calculation failed.' }
& $myo .\solve_networks.py w2lvar --repo $repo --out $out --seconds 24 --tau 0.29463740 --pf-scale 4 --rg-pf-scale 0.5
if ($LASTEXITCODE -ne 0) { throw 'W2Lvar calculation failed.' }

$runs = [ordered]@{
    'W2L ground recording' = 'W2L_nominal.json'
    'W2Lvar neural simulation' = 'w2lvar_tau0.29463740_pf4.0000000_gain0.5000000_24s.json'
}
$runs.GetEnumerator() | ForEach-Object {
    $result = Get-Content -Raw -LiteralPath (Join-Path $out $_.Value) | ConvertFrom-Json
    [pscustomobject]@{
        Condition = $_.Key
        'RG period (s)' = '{0:F5}' -f $result.timing.rg.period_s
        'PF onset (% cycle)' = '{0:F2}' -f (100 * $result.timing.lock.phase)
    }
} | Format-Table -AutoSize
~~~

For an independent final-trace check, append --repeat in a second process and compare the original and suffixed NPZ arrays. With the supplied result files in place, verify_calculations.py checks the transfer algebra, historical metrics, final gates, and saved fresh-process traces without rerunning the networks.

## Reproduce the bounded search

Use [the six PowerShell blocks after the completion record](#six-powershell-blocks). Each block includes its working directory and paths.

## Source locations

Paths below are relative to the Bipedal_Robot repository unless otherwise stated.

- Native source model. Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer_Standalone.asim. SHA-256 01ece6edcbcf17c274410b23f1ce7603eab288aadb946d6b548c5102ed5c1154.
- Native baseline. Code/MuJoCo_SNS/spinal/virtual_walker_20261031/runs/W2L_VirtualWalker_Newer/canonical108_ground_baseline_v1/trajectory.npz and its RESULT and ASSESSMENT JSONs.
- Native timing ladder, supported contact interventions, optimization, and repeat. Under that runs directory see TIMING_V1.json, CANONICAL108_HOME_VALIDATION.json, rustuna108_ground_home_v1/SUMMARY.json, and RUSTUNA108_WINNER_VERIFICATION.json.
- Gait2392 recipes and source hashes. See the source_sha256 field in each family run JSON and Code/MuJoCo_SNS/spinal/fsa_design_20261101/gait_dissertation_topology_audit.py. Original ground results are the full/WALK records in Code/MuJoCo_SNS/spinal/prune_results_w2lvar.jsonl, prune_results_s3k.jsonl, and prune_results_syn6.jsonl.
- Dynamic motor recruitment. Code/MuJoCo_SNS/spinal/fsa_results/fsa_backsolve_report.md. The paper and the solver links in the PDF point to the identified publication or pinned repository revision.

## Completion record

The native source hash, equilibrium balances, and finite-difference Jacobians were checked. The PF–Ia loop was checked against the native discrete kernel. Fresh-process recordings for each selected fit matched sample for sample. The revised PDF passed a ten-page render check and a script-link audit. The source model and existing gait recipes were not overwritten.

## Six PowerShell blocks

Paste blocks 1 through 6 in order on easteregg2. Each starts by changing to the solver directory, so you can open a new PowerShell window between blocks. Files in `recheck` carry the results from one block to the next. Wait for the PowerShell prompt to return before pasting the next block. If Python reports a traceback, address the error before continuing. If you only want to see the W2L and W2Lvar numbers, the shorter example near the top already prints those. The [option guide](#what-the-command-line-options-mean) and [script and function guide](#what-each-script-and-function-does) follow block 6.

### 1. Measure the original rhythm and test a slower or faster RG time constant

The W2L line analyzes a saved ground recording. The other nine lines simulate 12 seconds each with no mechanical model attached. For each Gait2392 family, the three settings use 100%, 85%, and 115% of its saved rhythm generator (RG) slow-inactivation time constant. Each call prints a summary and saves a JSON measurement file and an NPZ voltage trace.

~~~powershell
Set-Location -LiteralPath 'C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec03_Independent_Draft\W2L_solver' -ErrorAction Stop
$myo = 'D:\Anaconda\envs\myo\python.exe'
$repo = 'D:\GitHub\Bipedal_Robot'
$out = Join-Path $PWD 'recheck'

& $myo .\solve_networks.py W2L --repo $repo --out $out

& $myo .\solve_networks.py w2lvar --trial nominal --repo $repo --out $out
& $myo .\solve_networks.py w2lvar --trial low --repo $repo --out $out
& $myo .\solve_networks.py w2lvar --trial high --repo $repo --out $out

& $myo .\solve_networks.py syn6 --trial nominal --repo $repo --out $out
& $myo .\solve_networks.py syn6 --trial low --repo $repo --out $out
& $myo .\solve_networks.py syn6 --trial high --repo $repo --out $out

& $myo .\solve_networks.py s3k --trial nominal --repo $repo --out $out
& $myo .\solve_networks.py s3k --trial low --repo $repo --out $out
& $myo .\solve_networks.py s3k --trial high --repo $repo --out $out
~~~

### 2. Fit the RG period

Each command compares the measured RG period with 1.2334 s and 2.4668 s. The script tests the ends of a time-constant range, refines a solution when the measured periods fall on opposite sides of the target, and repeats a successful fit in a fresh Python process. These trials span 24 simulated seconds. Read `w2lvar_fit.json`, `syn6_fit.json`, and `s3k_fit.json` in `recheck`. At its saved drive, s3k had no eligible range enclosing the target. Block 4 tests a different drive.

~~~powershell
Set-Location -LiteralPath 'C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec03_Independent_Draft\W2L_solver' -ErrorAction Stop
$myo = 'D:\Anaconda\envs\myo\python.exe'
$repo = 'D:\GitHub\Bipedal_Robot'
$out = Join-Path $PWD 'recheck'

& $myo .\fit_timing.py w2lvar --repo $repo --out $out
& $myo .\fit_timing.py syn6 --repo $repo --out $out
& $myo .\fit_timing.py s3k --repo $repo --out $out
~~~

### 3. Fit PF onset for W2Lvar and syn6

The goal is for the selected pattern-formation (PF) channel to turn on 10% of a cycle after the right flexor RG, while keeping the RG period within 1% of 2.4668 s. For each family, the first command varies PF membrane capacitance. The `--gain` command varies the strength of the RG-to-PF connection. The last line tests both W2Lvar changes together.

~~~powershell
Set-Location -LiteralPath 'C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec03_Independent_Draft\W2L_solver' -ErrorAction Stop
$myo = 'D:\Anaconda\envs\myo\python.exe'
$repo = 'D:\GitHub\Bipedal_Robot'
$out = Join-Path $PWD 'recheck'

& $myo .\fit_phase.py w2lvar --repo $repo --out $out
& $myo .\fit_phase.py w2lvar --gain --repo $repo --out $out
& $myo .\fit_phase.py syn6 --repo $repo --out $out
& $myo .\fit_phase.py syn6 --gain --repo $repo --out $out
& $myo .\joint_phase_check.py --repo $repo --out $out
~~~

### 4. Recover the s3k rhythm and fit its timing

The first three commands hold the RG time constant at 0.30 s and test 1.2, 2.6, and 4.0 nA of drive. The next command uses 4.0 nA to fit the period and test PF capacitance. The last command fits the RG-to-PF conductance with that capacitance fixed at four times its original value.

~~~powershell
Set-Location -LiteralPath 'C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec03_Independent_Draft\W2L_solver' -ErrorAction Stop
$myo = 'D:\Anaconda\envs\myo\python.exe'
$repo = 'D:\GitHub\Bipedal_Robot'
$out = Join-Path $PWD 'recheck'

& $myo .\solve_networks.py s3k --tau 0.30 --seconds 24 --drive 1.2 --repo $repo --out $out
& $myo .\solve_networks.py s3k --tau 0.30 --seconds 24 --drive 2.6 --repo $repo --out $out
& $myo .\solve_networks.py s3k --tau 0.30 --seconds 24 --drive 4 --repo $repo --out $out
& $myo .\fit_s3k.py --repo $repo --out $out
& $myo .\s3k_phase_return.py --repo $repo --out $out
~~~

### 5. Check feedback and print the results

The first command computes the native W2L feedback gains and checks them against its discrete neural update. The second checks the transfer algebra, the historical ground records, and the saved original/repeat traces, then writes `verified_solutions.json`. The final lines print a labeled table. The W2L row describes the archived ground recording. The other rows describe the new neural timing fits.

~~~powershell
Set-Location -LiteralPath 'C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec03_Independent_Draft\W2L_solver' -ErrorAction Stop
$myo = 'D:\Anaconda\envs\myo\python.exe'
$repo = 'D:\GitHub\Bipedal_Robot'
$out = Join-Path $PWD 'recheck'

& $myo .\feedback_example.py --repo $repo --out $out
if ($LASTEXITCODE -ne 0) { throw 'W2L feedback calculation failed.' }
& $myo .\verify_calculations.py --repo $repo --out $out
if ($LASTEXITCODE -ne 0) { throw 'Verification failed. Check the results from blocks 1 through 4.' }

$w2l = Get-Content -Raw -LiteralPath (Join-Path $out 'W2L_nominal.json') | ConvertFrom-Json
$fits = Get-Content -Raw -LiteralPath (Join-Path $out 'verified_solutions.json') | ConvertFrom-Json
$rows = @(
    [pscustomobject]@{
        Condition = 'W2L ground recording'
        'RG period (s)' = '{0:F5}' -f $w2l.timing.rg.period_s
        'PF onset (%)' = '{0:F2}' -f (100 * $w2l.timing.lock.phase)
        'Repeat' = 'Archived recording'
    }
    foreach ($family in 'w2lvar', 's3k', 'syn6') {
        $fit = $fits.$family
        [pscustomobject]@{
            Condition = "$family neural fit"
            'RG period (s)' = '{0:F5}' -f $fit.T
            'PF onset (%)' = '{0:F2}' -f (100 * $fit.phase)
            'Repeat' = $(if ($fit.exact_repeat) { 'Exact' } else { 'Different' })
        }
    }
)
$rows | Format-Table -AutoSize
~~~

### 6. Plot these results and build the PDF

The plotter reads a folder named `results` beside its own `.py` file. This block copies the scripts and your `recheck` data into a report folder so the two figures use the measurements from blocks 1–5. It runs the TeX compiler twice, then prints the path to the rebuilt PDF. This produces the typeset report and its local solver links. The ZIP attachment in the distributed handoff PDF was added separately after typesetting.

~~~powershell
Set-Location -LiteralPath 'C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec03_Independent_Draft\W2L_solver' -ErrorAction Stop
$myo = 'D:\Anaconda\envs\myo\python.exe'
$latex = 'D:\MiKTeX\miktex\bin\x64\pdflatex.exe'
$out = Join-Path $PWD 'recheck'
$report = Join-Path $out 'report'
$solverCopy = Join-Path $report 'W2L_solver'
$resultCopy = Join-Path $solverCopy 'results'
$tex = Join-Path $solverCopy 'report_source'

if (-not (Test-Path -LiteralPath (Join-Path $out 'verified_solutions.json'))) {
    throw 'Finish block 5 before building the report.'
}
New-Item -ItemType Directory -Force -Path $resultCopy, $tex -ErrorAction Stop | Out-Null
Copy-Item -Path '.\*.py' -Destination $solverCopy -ErrorAction Stop
Copy-Item -LiteralPath '.\CHECKPOINT.md' -Destination $solverCopy -ErrorAction Stop
Copy-Item -Path (Join-Path $out '*.json'), (Join-Path $out '*.npz') -Destination $resultCopy -ErrorAction Stop
Copy-Item -Path '.\report_source\*.tex' -Destination $tex -ErrorAction Stop

& $myo (Join-Path $solverCopy 'plot_results.py')
if ($LASTEXITCODE -ne 0) { throw 'Plot generation failed.' }
Copy-Item -LiteralPath (Join-Path $solverCopy 'response.pdf'), (Join-Path $solverCopy 'rhythms.pdf') -Destination $tex -ErrorAction Stop

Push-Location -LiteralPath $tex -ErrorAction Stop
try {
    & $latex -interaction=nonstopmode -halt-on-error 'W2L_functional_subnetwork_worked_example.tex'
    if ($LASTEXITCODE -ne 0) { throw 'First PDF build failed.' }
    & $latex -interaction=nonstopmode -halt-on-error 'W2L_functional_subnetwork_worked_example.tex'
    if ($LASTEXITCODE -ne 0) { throw 'Second PDF build failed.' }
} finally {
    Pop-Location
}
$pdf = Join-Path $report 'W2L_functional_subnetwork_worked_example.pdf'
Copy-Item -LiteralPath (Join-Path $tex 'W2L_functional_subnetwork_worked_example.pdf') -Destination $pdf -ErrorAction Stop
Get-Item -LiteralPath $pdf | Select-Object -ExpandProperty FullName
~~~

## What the command-line options mean

In `& $myo .\solve_networks.py w2lvar --trial low --repo $repo --out $out`, PowerShell’s `&` runs the executable whose path is stored in `$myo`. Python opens the `.py` script. The words after its filename are **command-line arguments**. `w2lvar` is a **positional argument** that selects the controller. `--trial` is a **named option**, and `low` is its value. An option such as `--repeat` that turns something on without taking a value is called a **flag**. PowerShell variables such as `$repo` supply the values on the command line.

| Argument | Accepted by | Meaning and default |
|---|---|---|
| `family` (positional) | `solve_networks.py`, `fit_timing.py`, `fit_phase.py` | The solver accepts `W2L`, `w2lvar`, `syn6`, and `s3k`. The period fitter accepts the three Gait2392 families. The PF fitter accepts `w2lvar` and `syn6`. Use the exact capitalization shown. |
| `--repo PATH` | All calculation and verification scripts | Input repository root containing `Code` and `Neuromechanical_Models`. Defaults to `D:\GitHub\Bipedal_Robot`. |
| `--out PATH` | All calculation and verification scripts | Folder for generated measurements, and where later fitting and verification scripts read earlier measurements. Defaults to `results` beside the script. These commands explicitly use `recheck` to keep the supplied results. |
| `--trial low`, `--trial nominal`, `--trial high` | `solve_networks.py` | Choose one per Gait2392 run. Multiply the slow-inactivation time constant of the four RG cells by 0.85, 1.00 (default), or 1.15. For W2Lvar the saved value is 0.50493 s, so low and high use about 0.42919 s and 0.58067 s. The resulting rhythm period is measured from the trace. |
| `--tau SECONDS` | `solve_networks.py` | Set the RG slow-inactivation time constant directly, taking precedence over the trial multiplier. For example, `--tau 0.30` sets it to 0.30 s. |
| `--seconds SECONDS` | `solve_networks.py` | Duration of a Gait2392 neural simulation. Default 12 simulated seconds. The timing fits use 24 s. |
| `--drive NA` | `solve_networks.py` | Constant descending input in nanoamperes (nA). Defaults to the value saved for that controller. |
| `--pf-scale FACTOR` | `solve_networks.py` | Multiply the membrane capacitance of the selected PF channel on both sides. Default 1. With the membrane leak held fixed, a larger capacitance increases its passive time constant. |
| `--rg-pf-scale FACTOR` | `solve_networks.py` | Multiply the conductance from each flexor RG to its selected PF channel on the same side. Default 1. A factor of 0.5 halves these weights. |
| `--repeat` | `solve_networks.py` | Label this invocation’s files with `_repeat`. Run a second Python process at identical settings to obtain a new trace. The fitting and verification scripts compare the two saved traces. |
| `--gain` | `fit_phase.py` | Search RG-to-PF conductance scale. The default search varies PF capacitance scale. Use `--rg-pf-scale` on `solve_networks.py` when you already know the factor to apply. |
| `-h`, `--help` | Every listed Python script except `plot_results.py` | Print that script’s accepted arguments and exit. From the solver directory, enter `& $myo .\solve_networks.py --help`. |

The native `W2L` mode calculates its transfer from the source model and reads timing from an existing ground recording. The duration, drive, RG, and PF settings above control the three Gait2392 simulations. `plot_results.py` has fixed input and output locations and takes no command-line options.

## What each script and function does

Each `.py` filename below is a script you can run. The names in parentheses are Python functions inside those scripts.

| Script | Work it performs |
|---|---|
| `solve_networks.py` | `main` reads the arguments and saves a JSON summary and NPZ trace. `native` reads the W2L source model and archive. `gait` builds the requested Gait2392 controller, applies the selected settings, advances the network, and records the right flexor RG, the selected PF channel, and the motor neuron (MN). `local_solution` computes the pathway transfer function at a fixed operating point. `crossings` finds rising voltage events. `describe` uses those events to measure period and PF phase. |
| `fit_timing.py` | `fit` searches the RG slow time constant for the two target periods. Its `run` helper loads or generates one candidate. It saves the tested values and the selected fit, and compares a successful fit with a fresh process. |
| `fit_phase.py` | `fit` holds the selected RG time constant and searches for PF onset at 10% of the RG cycle. `run` measures the phase, checks that the period is still acceptable, and records each candidate. |
| `joint_phase_check.py` | Runs at script level. Combines W2Lvar’s selected RG time constant with the two PF adjustments tested in block 3, then checks the period, phase, and repeat trace. |
| `fit_s3k.py` | `run` evaluates a candidate at 4.0 nA, `search` refines a parameter between two measurements that enclose a target, `certify` compares fresh-process traces, and `save` checkpoints the search. |
| `s3k_phase_return.py` | `run` varies the bilateral flexor RG-to-PF weight at the recovered s3k setting with fourfold PF capacitance. `check` tests the phase tolerance and repeats a passing candidate. |
| `feedback_example.py` | `calculate` opens and closes the W2L PF–Ia feedback connection mathematically and compares the gains. `advance` takes one native 0.2 ms neural step to check the discrete response. Ia is the modeled spindle sensory relay. |
| `verify_calculations.py` | `verify` checks the RC ladder algebra, calculates the fitted pathway transfers, compares saved traces sample by sample, checks the archived ground metrics, and writes `verified_solutions.json`. |
| `plot_results.py` | Runs at script level. Reads JSON and NPZ files beside the script in `results`, then writes `response.pdf` and `rhythms.pdf`. The `pdflatex` commands in block 6 assemble those figures and the text into the worked-example PDF. |

Inside `solve_networks.py`, `read` loads a JSON file and `digest` calculates a source file’s SHA-256 checksum. In `local_solution`, `fraction` gives synaptic opening, `gates` calculates calcium gate equilibria and time constants, `rhs` evaluates the nonlinear state derivatives, and `transfer` evaluates the linearized input-to-output gain at a chosen complex frequency. The `edge` and `cell` helpers read connection and neuron parameters, `num` reads a numeric XML field, and `capture` retains the network built by the existing recipe loader for the Gait2392 calculation.


