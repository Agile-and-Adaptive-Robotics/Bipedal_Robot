# Reading and reproducing the right-side tests

The [fixed-insertion cam comparison](../PathAudit/FRAME_CHECK.md) uses the saved tibial insertion. The original search below allowed that insertion to move. In the exports, L0_mm and L0_m give the resting length $L_0$ of a BPA in millimetres and metres, respectively. L_m_m gives its current length $L_m$ and L_mt_m gives the full pathway length $L_{mt}$ in metres.

The directory containing this file is the working directory for the commands below. They use the surrounding Mesh_Optimization repository and the local CAD assembly. Preserve the saved runs by copying this directory to a sibling directory before re-running a search. The scripts write to their working directory or their own directory. The saved arrays are sufficient to inspect the reported results without redoing the searches.

## Files to use

| Question | Primary evidence | Code |
|---|---|---|
| Where is the robot knee? | [Home landmarks and assembly hash](registration.json), [241 stations](station_sweep.csv), [transforms](stations.mat) | [register.py](register.py) |
| What did each leg search change? | [Cam](cam_trials.csv), [hamstrings](semi_trials.csv), [calf](calf_trials.csv), [nine finalists](leg_comparison.csv) | [leg20.m](leg20.m), [legPaths.m](legPaths.m) |
| Which cable points are in contact? | [Ordered active points](cam_contacts.csv), [all three MATLAB solutions](cam_results.mat) | [plot_results.py](plot_results.py) |
| What are the six mounting positions? | [Dimensions and limits](lumbar_mounts.csv), [loads by pose](lumbar_angles.csv), [pair gaps](lumbar_pairs.csv) | [rail20.m](rail20.m), [check_results.py](check_results.py) |
| Why is the lumbar result provisional? | [Short vs full reach](installation.csv), [torque and activation](installation_poses.csv), [summary](installation_metrics.csv) | [installation.m](installation.m) |
| Which clearance checks failed? | [Original right-side envelopes](pack_witnesses.csv), [mirror test](mirror_screen.csv) | [pack_screen.py](pack_screen.py), [mirror_check.py](mirror_check.py) |
| Which locations should a new solver start from? | [Body-frame BPA endpoints](repaired_mounts.csv), [per-pose boxes](repaired_boxes.csv), [pair minima](repaired_pairs.csv), [triangle clearance bounds](repaired_surface.csv) | [repair_clearance.py](repair_clearance.py) |
| What is left to do? | [Engineering proposal](PACKAGING_PROPOSAL.md), [run history](CHECKPOINT.md) | [CAD cross sections](sections.py) |

In lumbar_angles.csv, F1 through F6 are tendon tensions in N, L1 through L6 are rigid centerline lengths in m, and strain1 through strain6 are fractional contractions. The raw MATLAB tables rail_dense.csv and rail_check.csv retain input columns opt_L and arm_E/B/R from the earlier four-line target table. Those columns are not the new six-line geometry. Use lumbar_angles.csv and lumbar_mounts.csv. In installation.csv, case 1 is the short loaded design, and case 2 is the longer BPA control. The column other_offset_mm is the modeled remaining closure after removing tendon stretch divided by travel gain. It is an effective displacement, not a measured bending displacement of a specific bracket.

In repaired_mounts.csv, points a and b are BPA end centers, in mm, expressed in the named link frame. The shift is relative to the provisional 26-BPA geometry before the local clearance correction. The labels cam, semi, and calf correspond to V, H, and G in the cross sections. In repaired_boxes.csv all six coordinates are in mm in the right thigh frame, expanded by the BPA radius of 19 mm plus 3 mm. The earlier exclusion_boxes.csv uses trial peak diameters. Use the **repaired** files for the strict branch. All of these files contain geometric placement candidates only.

## Machine and dependencies

- Host easteregg2, MATLAB R2025a, Python D:\Anaconda\envs\myo\python.exe, MuJoCo 2.3.7, OpenSim, NumPy, SciPy, Matplotlib, and VTK. Use the current scripts with the local model hash in registration.json.
- [Context loader](context20.m) reads the stock kinematics, original lumbar patch and travel cases, and [cam contour](../../../Vas_Pam_20mm_Result_cam_20261014_0416.mat). The leg target files are in [run_20261106_remaining20/targets](../../../../Functional_Routing_20261027/campaign_20261103/run_20261106_remaining20/targets). The lumbar target grid is [target_2d.csv](../PathAudit/target_2d.csv).
- The Python registration reads the saved model manifest in the local Dec11_CAD_Stepping/y7/joint handoff. Its model XML and meshes are external dependencies. A different CAD hash requires a new registration and a new pose sweep. No dynamics, hardware, or controller calls are required.

## Recheck the saved data

Run from PowerShell. The MATLAB verify commands use separate processes. The Python data checks recompute margins, counts, and finite-segment distances from stored arrays.

```powershell
hostname
$py = 'D:\Anaconda\envs\myo\python.exe'
& $py -B check_results.py
foreach ($group in 'cam','semi','calf') {
    matlab -singleCompThread -batch "leg20('$group','verify')"
}
matlab -singleCompThread -batch "installation(true)"
& $py -B repair_clearance.py --verify
```

## Rebuild stages in order

1. Run register.py. This checks the model version, timestep, and hash, and saves the actual knee transforms. The axis-aligned boxes in the later steps use this same thigh frame.
2. In separate MATLAB invocations run leg20('cam','search'), leg20('cam','dense'), and leg20('cam','verify'). Repeat for semi and calf. The fixed random seed is in leg20.m. The searches stopped at 465 scored candidates each, costing 83.2, 86.1, and 103.7 seconds, respectively. Each dense verification took about five to six seconds of computation plus MATLAB startup.
3. For the lumbar search, use back20('search',false), back20('dense',false), and back20('verify',false), then the same sequence with true for the common bundle. The searches used 945 and 360 iterations, taking 118.7 and 94.9 seconds. Both common-line candidates failed clearance. For the independent rails, rail_first.csv preserves the first six incomplete layouts. The first check failed because no complete layout had been saved. The revised rail20('search') skips those recorded attempts, starts at layout 7, and stops at the first qualifying coarse result. The successful 195-pose run is rail2_check.log. Run rail20('check') followed by run_rails.py for the 4,331-pose test and the independent repeat. Six single-thread MATLAB processes each handle one line, then a separate process aggregates results and checks equality. Dense lines took about 56–59 seconds each in parallel. Run installation(false) and installation(true) separately to isolate length sensitivity.
4. Run the Python geometry stages in order. For each stage with a --verify option, start a new Python process for verification. pack_screen.py produces the initial 72 layout checks. seed_bays.py tries outward offsets to 100 mm. hamstring_seeds.py varies rack shape and tilt. split_bays.py retains up to six alternatives per size and shift and tests pairs and groups of four. The initial trial retained four alternatives before the more diverse shortlist. reopen.py completes the hamstring search with individual BPAs and resamples the calf. The final coordinate sets are deterministic for the saved random seed. audit_bays.py uses the saved originals and repeat arrays at 1° increments. repair_clearance.py corrects the deficient gaps at 38 mm. mirror_check.py reflects these final BPAs about the midpoint of the two hip centers at neutral. The mirror test is a symmetric installation check. It makes no claim about all asymmetric possibilities.
5. Run check_results.py and plot_results.py, then sections.py. The last command uses the hip midplane in mirror_screen.json. The figure captions and alternate text describe what the plots establish.

The triangle clearance test samples BPA axes at intervals of at most 8 mm. With the endpoints included, a line segment with sample spacing h and minimum sampled triangle distance d has a continuous centerline distance of at least sqrt(max(0, d² − h²/4)). The proof projects the closest surface point onto the segment. An interior projection is within h/2 of a sample, and an endpoint projection is sampled exactly. Subtract the radius to obtain a lower bound for the rounded BPA. The reporting code caps distant bounds at 15 mm. This verifies an entire segment at each tested pose. It does not prove that a closed body contains no part of the BPA or that unsampled joint angles are clear.

The earlier right-side diagrams and their [source point sets](../PathAudit/paths.json) remain separate from the new cam and packaging diagrams. The CrossPoint is the first point after a change of body frame. A route may have two such changes.
