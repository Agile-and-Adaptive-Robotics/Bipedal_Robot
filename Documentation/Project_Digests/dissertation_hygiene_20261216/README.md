# Dissertation cleanup and retention

**Updated decisions, December 18:** See the [comparison with ZCode](COMPARISON_20261218.md).
Permanently retain the v34a defense deck and all existing README files. The
standalone FSA document has moved to research notes; the obsolete Draft_ZCode tree
is gone. The [knee-torque project index](../../Reports%20and%20Papers/Knee_Torque_Test/README.md)
documents retained reverse-pulley, packaging, and Blender work beyond dissertation
citations. Empty repository folders were removed on both machines. Current checks
and counts are in [VERIFICATION_20261218.json](VERIFICATION_20261218.json); the
December 16 totals below remain the historical record of that pass.

Ben requested removal of superseded dissertation drafts, preservation of three official editions, and a review of simulation data across tracked, ignored, external, and EB475WS4 locations. No manuscript prose, scientific values, simulation results, or live Overleaf files were revised during this cleanup.

## Completed

- Removed **14,187 files**, **7.66 GiB**, from **1,174 file/directory targets**. The [deletion record](DELETION_RECORD.csv) gives each target, reason, status, and recorded size. Directory sizes count their contents once.
- Preserved the three official editions as PDF plus complete source ZIP in [Submissions](../../Reports%20and%20Papers/Dissertation/Submissions/README.md). All six SHA-256 identities match; all three ZIPs pass CRC validation.
- Added **800 selected evidence and source files**, **184.12 MiB**, under [dissertation_evidence](../../../Code/MuJoCo_SNS/dissertation_evidence/README.md). Each file matches its recorded SHA-256, none is ignored by Git, and none exceeds 100 MiB. The [manifest](../../../Code/MuJoCo_SNS/dissertation_evidence/manifest.csv) maps its original location to its repository location.
- Kept active `Final` sources, chapter figures, scientific code, physical measurements, standalone FSA mathematics, and defense authoring assets. Retired `ProofFinal` and obsolete staging sources were removed. AGENTS.md and DISS_STATUS.md now identify this checkpoint so older instructions do not recreate them.
- Inventoried EB475WS4 through read-only access. No remote files were deleted.

Two research posters matched the initial dissertation-title filter. Both were restored byte-for-byte from their unchanged Git versions. Their records are marked `restored`, and they are excluded from the deletion totals.

## Official editions and working-source exception

| Edition | Location | Preservation |
|---|---|---|
| Committee, 27 October | [Committee_20261027](../../Reports%20and%20Papers/Dissertation/Submissions/Committee_20261027) | Exact named committee-review PDF and original source ZIP, recovered from EB475WS4 |
| Previous ETD, 23 November | [ETD_20261123](../../Reports%20and%20Papers/Dissertation/Submissions/ETD_20261123) | Exact ETD PDF and ETD_SUBMISSION_SOURCES.zip, recovered from EB475WS4 |
| Submitted, 16 December | [ETD_20261216](../../Reports%20and%20Papers/Dissertation/Submissions/ETD_20261216) | Exact 402-page submitted PDF and source snapshot from Finished |

The active [Final](../../Reports%20and%20Papers/Dissertation/Final) source tree remains. Three root downloads (`Bolen_Dissertation.pdf`, `Bolen_Dissertation.zip`, and `Bolen_Dissertation-ETD_Submission.zip`) were also retained pending Ben's answer about the preferred-abstract working version. They are not additional official editions. Do not use the current root PDF as the identity of the December submission; the immutable copy and its manifest establish that identity.

## Simulation review and deletion candidates

The inventory included every location Ben listed: `D:/Users/Ben Bolen`, `D:/temp`,
the sibling `Bipedal_Robot_Ignored` tree, repository `tmp`, `Neuromechanical_Models`,
`Code/MuJoCo_SNS`, `Code/Matlab/SNS_Simscape`, and the dissertation tree. It also
included the named defense PPTX, local Dissertation_Handoff directories, and the
corresponding EB475WS4 research locations. `ToolchainDefense_20261102` contains
78 files, about 91.95 MiB, including source and implementation notes; it was
retained as research provenance. SNS-Simscape and the AnimatLab model originals
were also retained. The sibling ignored-tree inventory is in `extra_files.csv`
under the external audit directory linked below.

The [simulation catalog](SIMULATIONS.md) covers 22 experiment families and distinguishes data already in the repository, newly copied evidence, and campaigns still external. A cited failure or comparison baseline can be necessary evidence even when it is not a successful walker. No new optimization or reproduction runs were performed.

The remaining space figures below are **pre-cleanup inventory sizes**, not promises that every byte is disposable. The exact folder lists and retention decisions are in [LOCAL_CAMPAIGNS.csv](LOCAL_CAMPAIGNS.csv), [EB475WS4.csv](EB475WS4.csv), and [REGENERABLE_CACHES.csv](REGENERABLE_CACHES.csv).

| Location | Inventory size | Decision |
|---|---:|---|
| D:/temp/queue_20261210 and queue_20261211 | 23.15 GiB combined | Remove unselected search trials after retaining every cited final configuration, baseline, source, initial state, and trajectory. Do not remove both queues wholesale yet. |
| D:/Users/Ben Bolen/NeuroCampaign_20261031 | 24.13 GiB | Keep reported W2L, spiking, postural, and comparison records; prune unreported trials after completing dependency relocation. |
| Repo tmp/TorsoPF_20261110 | 12.78 GiB | Preserve selected lumbar results and sources; older search trials are candidates. |
| D:/temp/biw2lvar_ground_20261208 | 11.14 GiB | Retain distinct reported ground, support, and recruitment experiments before pruning searches. |
| D:/temp/biw2l_lumbar_campaign_dec10 | 7.53 GiB | Retain selected lumbar configuration and matching baseline; review other trials. |
| D:/temp/miktex_repo | 5.82 GiB | Offline installer/package mirror; candidate after confirming active TeX installation and package availability. |
| D:/temp/dissertation_human_curriculum | 5.53 GiB | Retain reported curriculum winners, controls, reference inputs, and version information. |
| EB475WS4 D:/temp/gait_lib_staging | 17.61 GiB | Raw gait source data. Archive outside Git before pruning; derived gait reference arrays do not replace these sources for new IK analyses. |
| EB475WS4 dissertation Archive | 4.88 GiB | Superseded manuscript material is a deletion candidate now that official editions are protected. Separate embedded scientific evidence before deleting entire folders. |
| EB475WS4 D:/temp/miktex-repo | 5.79 GiB | Offline installer/package mirror; same installation verification needed. |

Some preserved scientific snapshots still name external source/model paths. Their large campaigns remain until those dependencies are moved and verified. The evidence packet is a preservation record, not a claim that every archived experiment already runs from a clean checkout.

## Defense deck and Git storage

The [defense backup instructions](DEFENSE_BACKUP.md) identify the original 207.78 MiB PPTX and the two review copies with different hashes. Permanently retain the original v34a deck; all three copies remain. A verified AARL Shared Drive backup does not authorize deleting it. No Drive upload was performed. Git LFS 3.7.1 is installed locally; normal GitHub storage rejects individual files over 100 MiB. [GitHub guidance](https://docs.github.com/en/repositories/working-with-files/managing-files/adding-a-file-to-a-repository?platform=windows).

Deleting tracked files removes working copies after commit; their old bytes remain in Git history. Local `.git` contains 19.88 GiB loose objects plus 10.46 GiB packed objects. EB475WS4 has roughly 16 GiB of Git objects. No history was rewritten, no commits or pushes were made, and no Git garbage collection was run. A later history cleanup needs coordinated backups and fresh clones; it is separate from this working-tree cleanup.

## What to commit

Review the tracked obsolete-manuscript deletions; add `Dissertation/Submissions`, `Code/MuJoCo_SNS/dissertation_evidence`, this report directory, and the AGENTS/DISS_STATUS checkpoint changes. The previously modified SNS GUI and connectome-app files were left as found and are not changes made by this cleanup. Do not add large search folders or the defense deck with ordinary Git.

The full machine inventories and cleanup scripts remain outside the repository at [D:/Dissertation_Records/Hygiene_20261216](<D:/Dissertation_Records/Hygiene_20261216>). They contain the complete pre-cleanup file inventory, extra ignored-folder inventory, remote inventory, candidate plan, and audit scripts. [Verification results](VERIFICATION.json) record the final checks.
