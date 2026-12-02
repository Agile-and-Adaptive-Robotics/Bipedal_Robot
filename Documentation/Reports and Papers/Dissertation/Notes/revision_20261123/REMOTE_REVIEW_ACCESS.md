# Remote review access — recovered through Remote Desktop

The existing easteregg2 Remote Desktop session was used to copy 16 small files (1,620,415 bytes) through its redirected EB475WS4 C drive. No further SSH connection was made. The source files and the unsent ZCode message were left unchanged. A temporary PowerShell window performed only directory creation, filtered file copying, and a destination listing.

Remote source: `D:\temp\zcode_dissertation_review\session_20261122` on easteregg2.

Received copies: `C:\Users\Ben Bolen\Dissertation_Handoff\ZCode_RDP_Reports`.

Read in full: CHECKPOINT.md (updated November 25), FINAL_REPORT_20261122.md (all 43 numbered findings), ZCODE_INDEPENDENT_FINDINGS.md, RUN_MANIFEST.md, COMPACT_REPORT_FOR_CHATGPT_REVIEWER.md, BIBLIOGRAPHY_FINDINGS_20261124.md, matlab_replay/SUMMARY.md, and spiking_v4/SUMMARY.md. The compact handoff's exclusion of the independent text review described the handoff contents, not a restriction Ben placed on ZCode's review. Both full text reviews have now been read.

The transfer inventory and local SHA-256 values are in TRANSFER_MANIFEST.json in the received-copy folder. Source hashes were not separately calculated. No PDF, source ZIP, simulation array, or build directory was copied. Supporting JSON and text files were copied for subsequent inspection; copying them does not establish a new replay or a full audit of their contents.

## Reconciliation limits

- Chapter 4 replay numbers and the cam-pressure label issue are now attributed to the actual MATLAB summary, rather than only Ben's forwarded messages. The 96.9 mm bend radius was explicitly not evaluated by that replay.
- The spiking summary confirms the standing-only scope and the walking-wrapper construction failure. The old burst scorer remains preview-only; its proposed replacement has not been accepted. No walking result is replaced by standing evidence.
- ZCode's older text review repeats 16.75% for legacy W2L support. That conflicts with Dot's proposed 33.51% recorded-sample correction and does not resolve the valid-slot question. The raw force log and sampling mask remain necessary.
- The Table 6.4 bundle was missing on easteregg2 when ZCode searched; the earlier local reconciliation records a delivered Timing bundle on EB475WS4. ZCode's missing-bundle statement is not proof the evidence is absent locally, and neither statement is a fresh retiming. These provenance facts do not require retaining both benchmark descriptions or adding a cell-count explanation; their importance remains an unapproved editorial question.
- The November 24 bibliography table concerns the older source. Compare its fields with the current bibliography before applying any remaining correction; do not count all 25 flagged entries as current errors.
- The four-demo manifest, W2L knee-anchor question, and provenance/impact of the 19 enabled muscles remain unresolved. No authorization to enable muscles follows from any report.

## Earlier SSH attempts — historical record

Exactly two connections were attempted previously, with retries disabled: hostname succeeded; a broad in-memory report-archive request timed out after 120 seconds and yielded no archive. That failed method did not establish missing files or denied access. The two-attempt budget remains exhausted.
