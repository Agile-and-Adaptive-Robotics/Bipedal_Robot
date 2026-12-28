# Comparison with ZCode's cleanup list

Ben's December 18 instructions supersede both December 16 lists. ZCode's original list remains at [D:/temp/Dec15_zcode/HYGIENE_LIST_20261216.md](<D:/temp/Dec15_zcode/HYGIENE_LIST_20261216.md>). This document records reconciled decisions and work completed; no submitted manuscript was revised.

## Agreement and differences

Both lists retain original measurements, cited simulation evidence, code, editable figures, and selected model configurations. Both identify large search campaigns and caches for later pruning. ZCode measured while the other cleanup was active, so its folder sizes and copied-file counts are snapshots, not the final state. ZCode mostly uses decimal MB/GB; the Codex report uses MiB/GiB. The deletion totals overlap and must not simply be added.

| Item | ZCode list | Reconciled decision |
|---|---|---|
| Defense v34a | Back up and verify, then delete | **Permanently retain the original PPTX.** The two review copies also remain because their hashes differ. A Shared Drive backup is an additional copy. |
| Archive/build_session1_sns_20261031_v1 through v5 | Keep because intentionally archived | No remaining purpose as official editions are preserved. All five were already removed locally in the December 16 cleanup; no restoration is needed. |
| Draft_ZCode_20261203 | Retain the whole directory because it holds FSA | Retain the FSA document and its table inputs as research, without retaining an extra dissertation draft tree. The FSA files have been relocated and the old draft directory removed. |
| Submitted files | Calls the three root downloads submitted files | Use [Submissions/manifest.json](../../Reports%20and%20Papers/Dissertation/Submissions/manifest.json) for exact edition identities. The root downloads include working abstract variants and must not redefine the immutable December submission. |
| Temporary fsa_build | Notes that it was deleted while the other catalog still listed it | Correct. The old catalog reference was stale. It now points to the retained research document. Deleted temporary logs and earlier table versions were not restored. |
| Existing README files | No blanket preservation rule | Keep all existing READMEs in folders and subfolders. An empty directory cannot contain a README; only genuinely empty directories are removed. |
| Research beyond dissertation citations | Primarily retain cited final results | Also retain the knee-torque journal project, reverse-pulley optimization, packaging studies, Blender scenes, and their source/data dependencies, including unfinished and failed candidates needed for continuation. |
| Whole training/toolchain directories | Some marked deletable after the selected evidence is committed | Do not infer that a summary or a small copied subset replaces every source, initial condition, or trial in the original campaign. Retain external campaigns until dependencies and additional valuable records have been reviewed. |

## Is the FSA example in the submitted dissertation?

Yes, its methods and a conductance example are in the dissertation. In the preserved December 16 source ZIP, Appendix D (`chapters/95-AppendixD.tex`) contains neuron equations, conductance design, transfer functions, Elmore delay, sampled updates, and stability. Appendix F (`chapters/97-AppendixF.tex`) contains the worked sensory conductance calculation and results. Chapter 6 points readers to those sections.

That ZIP does **not** contain `FSA_WORKED_EXAMPLE.tex`, `FSA_WORKED_EXAMPLE.pdf`, or the twelve standalone `FSA_tab_*.tex` files. The standalone TeX includes additional historical design and numerical-table material. It is not an identical file copy of the submitted appendix. The complete research document now lives in [FSA_Worked_Example](../../Research%20Notes/FSA_Worked_Example/README.md). Its files were moved with checksum verification; neither their mathematics nor the dissertation was changed.

The old draft also contained twelve figure/source assets distinct from the active figure tree. They were retained in [Retained_Figure_Inputs](../../Research%20Notes/Retained_Figure_Inputs/Dec03_Review/README.md). Four obsolete table-preview PNGs were deleted. [Relocation record](OLD_DRAFT_RELOCATION_20261218.csv).

## Knee-torque journal continuation

Use the [project README](../../Reports%20and%20Papers/Knee_Torque_Test/README.md) for the manuscript, supplement, raw test data, adopted identification records, optimization studies, packaging source, CAD, and Blender scenes.

The reverse-pulley study and all four `.blend`/`.blend1` scene files were already tracked. The main gaps were ignored later routing/packaging runs, small untracked helper scripts in `tmp/functional_routing_20261103`, and registered CAD meshes used by the packaging machinery. The helpers were copied to `Mesh_Optimization/Research_Archive/functional_routing_helpers`; original files remain intact. Ignore-rule changes make the studies, result files, editable figure inputs, and CAD meshes available to GitHub Desktop. Python caches, MATLAB autosaves, and LaTeX compilation byproducts remain local.

[KNEE_PROJECT_FILES.csv](KNEE_PROJECT_FILES.csv) gives file identities and Git status, and [KNEE_HELPER_MIGRATION.csv](KNEE_HELPER_MIGRATION.csv) maps helper originals to retained copies. Retention does not convert unfinished studies or unresolved hardware assumptions into validated results. Existing qualification notes and READMEs remain with the studies.

## Additional cited simulation evidence

The comparison identified saved records that had not yet been copied from external locations. They are now retained under [additional_cited_trials](../../../Code/MuJoCo_SNS/dissertation_evidence/additional_cited_trials): the four curriculum-stage runs, W2L pathway interventions and repeat controls, the cited AARL biped trial and source, December 13 W2L standing records, Li statics and MATLAB data, robot connectome exports, and the cited Hunt-PT trial. Checksums and original paths are in the [evidence manifest](../../../Code/MuJoCo_SNS/dissertation_evidence/manifest.csv). External originals remain intact because some scripts still use those paths.

## Verification and empty directories

The completed pass retained **371 README files**, removed **150 empty directories
locally** and **88 on EB475WS4**, and prepared **2,783 knee-project files**
(about **594 MiB**) for GitHub Desktop review beyond the files already tracked.
The complete selected simulation evidence packet now contains **1,199 files**.
The README count includes two documentation indexes updated in this pass; the
remaining README files were unchanged. Empty-directory removals reported no errors.

[VERIFICATION_20261218.json](VERIFICATION_20261218.json) records the final counts and checks. [EMPTY_DIRECTORIES_20261218.csv](EMPTY_DIRECTORIES_20261218.csv) lists removals from both repositories. Git metadata and junctions were excluded. [README_RETENTION_20261218.csv](README_RETENTION_20261218.csv) records hashes of local README files preserved through the pass.

All six official submission files and the original defense deck still match their recorded hashes. Preserved scientific copies were hash-verified. No simulation was rerun, no manuscript content was edited, and no commit, push, or history rewrite was made. The new files are prepared for Ben's GitHub Desktop review and commit.
