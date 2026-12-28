# Knee-torque journal project: continuation files

This project remains active after dissertation submission. Retain its source, measurements, optimization runs, packaging studies, editable figures, CAD, and Blender scenes even when a result was not cited in the dissertation. The [retention manifest](../../Project_Digests/dissertation_hygiene_20261216/KNEE_PROJECT_FILES.csv) records file sizes, Git visibility, and checksums from the December 18 preservation pass.

## Manuscript and experimental data

| Purpose | Location |
|---|---|
| Main article source | [ProofFinal/Main.tex](ProofFinal/Main.tex) |
| Supplement source | [frontiers_SupplementaryMaterial.tex](ProofFinal/frontiers_SupplementaryMaterial.tex) |
| Editable figures and figure ingredients | [Figures](Figures), including FIG, PSD, PPTX, SVG, MATLAB, and Python inputs |
| Tables and spreadsheets | [Tables](Tables) |
| Identification data and evaluators | [Testing_Data/2022_02_Festo](../../../Testing_Data/2022_02_Festo) |
| Later physical tests and workbooks | [Testing_Data/2026_06_Festo](../../../Testing_Data/2026_06_Festo) |
| Force models and shared MATLAB functions | [Code/Matlab/Functions](../../../Code/Matlab/Functions) and [Robot_Data](../../../Code/Matlab/Robot_Data) |
| Test-jig and redesigned-knee CAD | [Biomimetics_2022-Knee_Test](../../../Solid_Models/Biomimetics_2022-Knee_Test) |

The adopted identification records remain flexor row 77 in `minimizeFlxPin10_results.mat` and extensor row 32 in `minimizeExt10mmX3_results.mat`. Read the recorded training/validation selection and measurement conventions before fitting new data. Preservation does not turn earlier superseded parameter picks into the adopted values.

## Optimization and packaging

| Workstream | Source and results |
|---|---|
| Current knee design machinery | [Mesh_Optimization](../../../Code/Matlab/Mesh_Optimization), including `buildKneeFlexorContext20mm.m`, `buildKneeExtContext20mm.m`, and the extensor-cam functions |
| Reverse-pulley placement study | [Vastus medialis reverse-pulley README](../../../Code/Matlab/Mesh_Optimization/Results/vasmed_reverse_pulley_20261028/README_vasmed_reverse_pulley_20261028.md), including result MAT files, validation logs, SHA1 list, and editable plots |
| Pulley configuration surveys | [BiPulley_surveys](../../../Code/Matlab/Mesh_Optimization/Results/BiPulley_surveys) and the adjacent summary CSVs in [Results](../../../Code/Matlab/Mesh_Optimization/Results) |
| Functional-routing source and studies | [Functional_Routing_20261027](../../../Code/Matlab/Mesh_Optimization/Functional_Routing_20261027) |
| Layered packaging and hardware candidates | [Packaging README](../../../Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/packaging_v2/README.md), including distance fields, attachment patches, knee assembly, cam variables, and verification records |
| Geometry and reoptimization audit | [audit_20261105](../../../Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/audit_20261105), including before-repair sources and corrected configurations |
| Existing paper figure and survey drivers | [tmp/paper_bridge](../../../tmp/paper_bridge), especially `figscripts` and `opt_improve_20261022`; this named research directory is protected from general tmp deletion |
| Additional routing and packaging helpers | [Research_Archive/functional_routing_helpers](../../../Code/Matlab/Mesh_Optimization/Research_Archive/functional_routing_helpers/README.md), copied from the untracked temporary helper directory |
| Registered robot CAD mesh inputs | [robot_torso/meshes](../../../Code/MuJoCo_SNS/robot_torso/meshes), retained in place so geometry source paths remain valid |

The later `campaign_20261103/run_*` studies are retained for continuation, including failed, unfinished, and superseded candidates. Their presence is not evidence that all objectives or hardware constraints passed. The packaging README records unresolved hardware capacity, clearance, registration, and placeholder assumptions; preserve those qualifications with the data.

## Blender

The four scene files below were already tracked before this cleanup. Keep their backups, nearby scripts, registration information, OpenSim models, and verification JSON together.

- [Latest_Routes_OpenSim_Matched.blend](../../../Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/audit_20261105/Latest_Routes_OpenSim_Matched.blend) and its `.blend1` backup.
- [Repaired_Routes_OpenSim_Matched.blend](../../../Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/audit_20261105/Repaired_Routes_OpenSim_Matched.blend) and its `.blend1` backup.

## Retention and Git

Keep every existing README, including those in subfolders. The repository ignore rules now allow the routing/packaging studies and result directories to appear in GitHub Desktop. Review and commit those additions with the retention report; no agent commit or push was made. Regenerable Python caches, MATLAB autosaves, and LaTeX compilation byproducts remain local.

This index documents existing work. No solver was rerun, no numerical result was revised, and no manuscript was edited during preservation.
