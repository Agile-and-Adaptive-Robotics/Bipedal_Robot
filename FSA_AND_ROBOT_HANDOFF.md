# From a named neural transfer function to the AARL robot

This guide covers the general functional subnetwork approach (FSA) solver, the inverse and forward motion tests, and the actuator routing work through December 13, 2026. It separates the dissertation evidence from subsequent design experiments.

**Start here** for the [solver](Code/MuJoCo_SNS/spinal/fsa_transfer/README.md), [controller experiments](file:///D:/temp/FSA_trajectory_20261212/index.html), [27-site inventory](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/REPORT.md), [joint torque maps](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/PathAudit/GaitBoxes/Right_side_torque_and_gait.pdf), or [packaging assessment](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/Recheck/SUMMARY.md).

Relative links lead into this repository. Links marked local or beginning with `file:///` require the files on easteregg2. GitHub may suppress local links. Open `D:\temp\FSA_commit_review_20261213\index.html` in a local browser for a clickable [local file index](file:///D:/temp/FSA_commit_review_20261213/index.html), including the CAD exports, Connectome Editor projects, review files, and ignored inputs. The index also includes the file-by-file Git review as a snapshot of this working tree.

## 1. What does the general solver calculate?

Given a nonspiking network, two neuron names, and an operating point, the [solver](Code/MuJoCo_SNS/spinal/fsa_transfer/) computes a small-signal transfer function. The input can be an imposed membrane voltage or injected current. The output is a change in membrane voltage. It retains the influence of intermediate neurons, feedback connections, and dynamic ion gates during elimination. A voltage clamp fixes the input cell's voltage, whereas a current input allows it to evolve.

The [network adapters](Code/MuJoCo_SNS/spinal/fsa_transfer/network.py) load an AnimatLab standalone network, a fitted controller archive, or [parameterized JSON](Code/MuJoCo_SNS/spinal/fsa_transfer/example.json). The [reduction](Code/MuJoCo_SNS/spinal/fsa_transfer/reduction.py) uses the complex Laplace variable $s$. The [exporter](Code/MuJoCo_SNS/spinal/fsa_transfer/report.py) saves the scalar equations, coefficients, full linearization, poles, and numerical comparisons. Large expressions use a sequence of scalar equations to keep repeated terms manageable.

From `Code\MuJoCo_SNS\spinal` on easteregg2, use a fresh output folder.

~~~powershell
$py = 'D:\Anaconda\envs\myo\python.exe'
& $py -m fsa_transfer fsa_transfer/example.json --input RG --output MN --out D:\temp\fsa_example_new
& $py -m fsa_transfer W2L --input 'R RG flx' --output 'R Knee MN flx' --drive voltage --out D:\temp\fsa_w2l_new
~~~

| Native W2L input | DC gain at the knee flexor motor neuron | Largest absolute discrepancy with the full linearized response | Relative complex error at 1 Hz against the nonlinear simulation |
|---|---:|---:|---:|
| [Voltage](file:///D:/temp/W2L_FSA_transfer_20261212/voltage/symbolic.txt) | 0.51905963 mV/mV | 8.82 × 10⁻¹⁶ | 0.441% |
| [Current](file:///D:/temp/W2L_FSA_transfer_20261212/current/symbolic.txt) | 0.57196798 mV/nA | 5.49 × 10⁻¹⁵ | 1.781% |

The original 12-muscle W2L has 108 neurons, 216 chemical synapses, and 48 dynamic gate states. The [nonlinear comparison](Code/MuJoCo_SNS/spinal/fsa_transfer/w2l_check.py) used paired positive and negative 1 Hz perturbations. See the local [results and assumptions](file:///D:/temp/W2L_FSA_transfer_20261212/SUMMARY.md), [recordings](file:///D:/temp/W2L_FSA_transfer_20261212/voltage/), and [checkpoint](file:///D:/temp/W2L_FSA_transfer_20261212/CHECKPOINT.md).

The fitted 20-muscle network has different wiring. In that archive the right flexor rhythm generator (RG) has no directed path to the right knee flexor motor neuron (MN). The corresponding transfer is zero. The knee and ankle flexor pattern formation (PF) neuron drives the MN. See the [connectivity trace](file:///D:/temp/W2L_FSA_transfer_20261212/fitted_connectivity.json) and [PF result](file:///D:/temp/W2L_FSA_transfer_20261212/fitted_PF/).

The [family adapters](Code/MuJoCo_SNS/spinal/fsa_transfer/families.py) cover W2Lvar, s3k, syn6, and two BiW2Lvar+ configurations. The [five frequency checks](file:///D:/temp/W2L_FSA_transfer_20261212/gait_families/SUMMARY.md) agreed within 10⁻¹⁴ mV/mV. Every tested equilibrium had an unstable mode. Use these comparisons to verify the algebra. Stride stability, timing, and spiking responses require separate tests. Source voltages are preserved by default. The [alternative 20 mV range](file:///D:/temp/W2L_FSA_transfer_20261212/fsa20/) is a separate design experiment.

## 2. How far did the inverse calculation and controller fitting get?

[IK backsolve](Code/MuJoCo_SNS/spinal/bsolve_ik.py) exports activation, signed actuator force, tension, passive and full force, heel positions, and vertical ground reactions. [Inverse analysis](Code/MuJoCo_SNS/spinal/fsa_transfer/inverse.py) converts these to [muscle targets](file:///D:/temp/W2L_FSA_transfer_20261212/ik/muscle_targets.csv) and a separate [W2L standing example](file:///D:/temp/W2L_FSA_transfer_20261212/ik/W2L_static.csv). The original human fit left a 34.35% mean relative torque residual. Treat the tensions as model estimates. The belt speed and direction were unconfirmed, so the [inverse report](file:///D:/temp/W2L_FSA_transfer_20261212/ik/inverse.json) leaves stride length unset.

The subsequent [eight-step experiment](file:///D:/temp/FSA_trajectory_20261212/SUMMARY.md) went from prescribed poses to inverse dynamics, recruitment, actuator commands, MN targets, synapse fitting, timing, and forward simulation. The target period was 1.234703 s. The timing check disabled sensory currents. The forward trials restored live feedback in MuJoCo 2.3.7 at 2 ms.

| Model and saved trials | RG and PF period | RMS timing error across eight transitions | Torque error after PF and Ib fitting | Completed the target stride |
|---|---:|---:|---:|---|
| [Gait2392 human](file:///D:/temp/FSA_trajectory_20261212/human/) | 1.234667 s | 19.69 ms | 47.55% | No |
| [Mirrored robotbody](file:///D:/temp/FSA_trajectory_20261212/robotbody/) | 1.235333 s | 19.19 ms | 47.65% | No |
| [AARL with lumbar PF](file:///D:/temp/FSA_trajectory_20261212/AARL/) | 1.234667 s | 19.69 ms | 39.85% | No |

Timing was close. The neural commands still left substantial torque errors. Use each model's `handoffs.csv`, `PF_Ib_conductances.csv`, and `07_complete_timing.json`, the [torque overlays](file:///D:/temp/FSA_trajectory_20261212/torque.png), and the [run history](file:///D:/temp/FSA_trajectory_20261212/CHECKPOINT.md). For the contact sensitivity test use `08_ground_cold`. The `08_ground_load` trials depended on the previous solver state.

The [original drawings and foot check](file:///D:/temp/FSA_commit_review_20261213/index.html#drawings) distinguish robot2372 from AARL Y7. [Extraction code](file:///D:/temp/robot_connectomes_20261212/) and [new feedback projects](file:///D:/temp/FSA_trajectory_20261212/) are local. The [264-cell robotbody](file:///D:/temp/FSA_trajectory_20261212/robotbody_feedback.png) and [274-cell AARL](file:///D:/temp/FSA_trajectory_20261212/AARL_feedback.png) variants test additional Ia, II, and Ib pathways. The latter includes a separate three-axis lumbar PF module. See the [interneuron tests](file:///D:/temp/FSA_trajectory_20261212/AARL/interneurons/), [ankle travel and cable tests](file:///D:/temp/FSA_trajectory_20261212/AARL/ankle_check/), and [erector spinae audit](file:///D:/temp/FSA_trajectory_20261212/erector_audit/README.md).

**Keep the Y7 placement test separate.** The supported CAD model used a phase reference, torque allocation, pressure control, and movable toes. With 77.5% body-weight support, zero of twelve scored touchdowns met both placement criteria in the original configuration and eight of twelve did so after revision. All twelve revised placements reached 35 mm ahead of the same-side hip. Three right and five left also landed ahead of the opposite ankle. The controller settings and assumed tendon lengths changed together. The [local evidence index](file:///D:/temp/FSA_commit_review_20261213/index.html) links to the underlying events, the recalculation, and the model files.

## 3. Which 27-site design do I need?

| Purpose | Design option in the [loader](Code/MuJoCo_SNS/robotbody_survey.py) | BPAs per side | Files |
|---|---|---:|---|
| Survey baseline | `baseline` | 51 | [Preserved survey](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Sources/Table412/) |
| Historical optimized sizing behind Table 4.12 | `selected`, retained for old run manifests | 69 | [Original configurations](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Sources/Table412/route_configurations.csv) |
| Subsequent designs using 20 mm BPAs at the eight former 40 mm sites | `optimized` | 117 | [Current configurations](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/route_configurations.csv) and [path coordinates](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/route_points.csv) |
| Supported AARL simulation | Separate CAD installation assumptions | 72 | [Saved CAD trials](file:///D:/temp/cad_dec11_placement/) |

For dissertation edits use the [angular coverage table](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Sources/area_coverage_20261031.csv) and [quadrature calculation](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Sources/area_coverage_20261031.py). The mean across 27 sites rose from 37.35% to 65.81% for signed torque and from 93.00% to 99.31% for positive tension. Each site's sampled range was weighted and normalized separately. These numbers describe individual routes. Neither metric tests simultaneous packaging or material strength.

For the later study, [run20.m](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/run20.m) drives the [search and replay](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/fit20.m). [publish20.py](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/publish20.py) writes the new inventory. Preserve the archived data and copy the working folder before regenerating outputs. The [eight verified rows](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/summary.csv) name the final MATLAB files. Four 20 mm BPAs per original 40 mm BPA was the stipulated starting substitution. The [independent count and moment-arm checks](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/PathAudit/SUMMARY.md) evaluate that assumption. The rerouted robotbody still needs installation dimensions specific to its paths.

## 4. Geometry, torque, and packaging

- **Frame ownership.** The [corrected path figure](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/PathAudit/eight_paths_verified.png) stars the first point fixed in the next body's frame. See the [frame checks](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/PathAudit/FRAME_CHECK.md) for gluteus maximus F3, semimembranosus F2 and T4, and the vastus intermedius cam. With the tibial insertion fixed at T9, shortening the tendon from 566.373 to 538.815 mm changed the seven-BPA cam result from 38/121 to 121/121 static targets.
- **Knee.** The [landmark table](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/PathAudit/GaitBoxes/knee_landmarks.csv) and [MATLAB transforms](Code/Matlab/Mesh_Optimization/buildKneeExtContext20mm.m) distinguish the upper posterior femoral pin, the instantaneous center, and the tibial datum. At home, the [exported CAD](Neuromechanical_Models/AH001_Simscape_Repair/cad/export/ah001_full.xml) and MuJoCo agree on the hip-to-pin vector. Relative to the Gait2392 tibia origin with hip centers aligned, the upper pin is 21.85 mm anterior and 44.58 mm inferior. The historical source of this offset remains open. The simulation transferred knee moments as functions of angle and pressure. The physical cam and bracket locations still need registration.
- **Foot and muscle targets.** The [12-route audit and gait plots](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/PathAudit/GaitBoxes/SUMMARY.md) identify a missing talus-to-calcaneus offset in both gastrocnemius paths of the reduced survey. In the separate ankle torque check, medial remained at 25/25 and lateral improved from 5/25 to 13/25. The [target definitions](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/PathAudit/GaitBoxes/targets.csv) combine the three compartments of adductor magnus and the three of gluteus maximus separately. The other 25 sites use individual muscles. The normal and crouch rectangles indicate angle extrema. They do not measure dynamic gait torque.
- **Packaging.** The [screen](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/Recheck/SUMMARY.md) placed 26 of 30 right-side BPAs in the tested subset. Four calf BPAs remained unplaced, and mirroring produced 15 overlapping pairs at neutral. The [proposal](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/Recheck/PACKAGING_PROPOSAL.md) describes placing deeper routes first, reserving space over multiple poses, and reopening conflicting choices. Start with the [reproduction guide](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/Recheck/REPRODUCE.md). $L_0$ is resting BPA length, $L_m$ is current BPA length, and $L_{mt}$ is full pathway length.

## Local dependencies and recovery

A fresh checkout can run the small JSON solver example. Restoring these inputs is necessary for the corresponding archived studies. Preserve the originals on easteregg2.

| Study | Local input or output |
|---|---|
| W2L nonlinear and static comparisons | [Standalone network](file:///D:/GitHub/Bipedal_Robot/Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031/W2L_VirtualWalker_Newer_Standalone.asim), [import audit](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/virtual_walker_20261031/runs/W2L_VirtualWalker_Newer/IMPORT_AUDIT.json), [static recruitment](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/physics_fidelity/runs/canonical_12II/ik_reference/STATIC_RECRUITMENT.json) |
| Fitted biarticular W2L | [20-muscle controller](file:///D:/temp/W2L_Deng_comparison_20261210/Li_Deng_biarticular/cold_solve_handoffs/W2L_fitted_controller.npz) |
| BiW2Lvar+ | [Base weights](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/hunt_training/runs/fitted/), [four-cell configuration and weights](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/hunt_training/runs/fourcell_hunt_20261029_v1/) |
| Routing and clearance | [Lumbar candidates](file:///D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Slide57/erector_rerun/), [leg targets](file:///D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/run_20261106_remaining20/targets/), [prior packaging study](file:///D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/run_20261106_whole_leg_pack/WHOLE_LEG_PACKAGING_REPORT.md) |
| Resume later | [Design log](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/CHECKPOINT.md), [gait log](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/PathAudit/GaitBoxes/CHECKPOINT.md), [packaging log](Code/Matlab/Mesh_Optimization/Results/KompareXXVII/Optimization20mm/Recheck/CHECKPOINT.md) |

The two CAD rendering scripts in [AH001 Simscape Repair](Neuromechanical_Models/AH001_Simscape_Repair/scripts/) still set their repository root to the laptop checkout. Check that setting before regenerating views on another computer. The separate combined-controller report referenced in the solver README lives in [the local December 11 study](file:///D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal/reports_20261211/REPORT.md).

### Finding the original files if the index moves

The [local review folder](file:///D:/temp/FSA_commit_review_20261213/) includes [recommended paths](file:///D:/temp/FSA_commit_review_20261213/recommended.txt) and [all decisions](file:///D:/temp/FSA_commit_review_20261213/all_changes.csv). Those lists describe the unstaged changes at base commit `1e8e05ba`. They cover the solver and backsolve, revised sizing with the archived tables and their readers, validation data and figures, and this guide. Use the lists only for that review.

The Windows paths below use the account's profile and user name. The evidence belongs to the local machine. A Git checkout alone will omit these folders.

| Where to start | What to recover |
|---|---|
| `%USERPROFILE%\Dissertation_Handoff\Advisor_Scoring\Dec13_Submission_Check` | `SUBMISSION_PLAN.md`, the event recount, and `KneeOrigin\README.md` with the static check and CAD input hashes |
| `%USERPROFILE%\Dissertation_Handoff\Advisor_Scoring\Dec11_Dissertation_Y7\Evidence` | `Original\events.csv`, `Tuned\events.csv`, and the knee torque transfer code |
| `%USERPROFILE%\Dissertation_Handoff\Advisor_Scoring\Dec11_CAD_Stepping\y7` | Y7 controller and `joint\native_bpa.json`, which names the CAD simulation model |
| `D:\Users\%USERNAME%\CAD3DOF_20261102` | CAD meshes and `anatomical_revision\models\toe_base_passive_nominal.xml` |
| `D:\Users\%USERNAME%\Connectome_Editor_Projects\Robot_controllers` | Original robot2372 and AARL Y7 editor projects, figures, and toe-angle data |

The local submission review keeps the one-page abstract qualitative. Use the results chapters and appendices for the numerical comparisons.
