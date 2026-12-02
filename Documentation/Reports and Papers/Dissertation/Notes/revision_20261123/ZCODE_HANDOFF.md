# ZCode dissertation handoff

Start with this file, then read the current open review. This is a working-source and proposal handoff for Ben to commit and push. It is not approval to submit, replace an ETD file, apply pending text, or change a model.

Only explicitly attributed Ben rulings and assignments are author instructions. Codex recommendations are unapproved proposals, including any written as imperatives. ZCode should assess their importance against the three advisor questions and may recommend no change, shortening, or omission.

On easteregg2, preserve ZCode’s existing uncommitted work. After Ben pushes, read the new commit with `git show` or in a separate worktree before reconciling it; do not reset or overwrite that machine’s working copy to obtain this handoff.

## Current text and proposed text

| Material | Repository-relative location | Meaning |
|---|---|---|
| Working manuscript | `Documentation/Reports and Papers/Dissertation/Final/main.tex` and `Final/chapters/` | Current local working text. Presence in this tree does not establish approval of every prior edit; use the explicit approval states in the review. |
| Current full proof | `Notes/revision_20261123/WORKING_DISSERTATION.pdf` | 360-page working proof; not the submitted ETD. |
| Pending proposals | `Notes/revision_20261123/UNRESOLVED_PROPOSED_CHANGES.md` and `.pdf` | 76 numbered open entries in manuscript order. Each keeps the full problem, original passage, Codex proposal, ZCode proposal/availability, and approval state together. |
| Structured entries | `Notes/revision_20261123/OPEN_REVIEW_ITEMS.json` | Same active entries; stable review IDs remain valid if display numbers change. |
| Figure work | `Figures/` and `Notes/revision_20261123/FULL_FIGURE_AUDIT_REPORT.md` | Active figures, alt text, preserved source ingredients, and bounded audit evidence. |
| Historical comparison | `Notes/revision_20261123/FIGURE_COMPARISON_COMPANION.pdf` | Earlier side-by-side candidate figures. These candidate plates are historical; active Figures files govern the current proof. |

Paths beginning with Notes or Figures above are relative to the dissertation directory. Use Final, not ProofFinal or an archived source ZIP. The root Bolen_Dissertation.pdf is the separately recorded 356-page ETD version; it is not this 360-page working proof. The official Friday submission is a different 353-page PDF identified in OFFICIAL_FRIDAY_SUBMISSION_RECORD.json; it was not replaced here.

## Ownership and rulings

- **ZCode owns investigation of the 19 enabled muscles.** Ben did not authorize enabling them. Establish the force-enable flags in the actual diagnostic and trial models and their effects; do not accept Codex’s withdrawn claim that all 19 were necessary. Stable items 70–71 (display 50–51) retain the correction. Codex is not investigating or changing this model.
- **Codex owns figure edits and regeneration checks.** Figures 4.13 and 4.14 use the author-selected Codex layout. MATLAB entry points are `Figures/30-torque/Components/validation_review/plot_extensor_validation.m` and `plot_flexor_validation.m`; read MATLAB_PLOTTING.md there. Preserve the saved data, 620 kPa prediction, original measurements, and explicit pressure-group threshold.
- **Ben decides pending manuscript and model changes.** Do not infer approval from current wording, a proposed replacement, an old score, or a successful numerical replay. Preserve the finalized abstract, acknowledgments except the requested “and”, protected Chapter 3 scientific content/artwork, and Chapter 2 ethics position.
- Preserve original extensor training trials 5, 6, 7, validation trials 1, 2, 8, and the 60%/57% reductions. The later rerun does not supersede them. Use “training trials” and “validation trials.”
- The first 60–100° flexor interval remains unchanged by Ben’s ruling. Only the separate ±20% / 78–103° clause is reopened.

## Reading sequence and evidence

1. Read the first-page three advisor questions and all 76 active entries. Exact highlighted spans are distinguished from paragraph-level comment scope; read the full passage, especially the recent Chapter 6 entries.
2. Full ZCode reports and the November 25 checkpoint are preserved byte-for-byte in `ZCode_sources/`, with SOURCE_MANIFEST.json. The compact report never restricted ZCode’s full text review. These reports address the older 353-page source, so compare findings with the current working text.
3. Actual advisor captures are `Notes/advisor_feedback_20261125/LIVE_ANCHORS.json` and `Notes/advisor_feedback_20261201/LIVE_ANCHORS.json`. Scores and passage judgments are in the matching advisor_scoring folders. The total 527 events / −703 is feedback accounting, not a dissertation grade. Pending proposals are unapproved and unassessed; retrieval output is not evidence of acceptance.
4. For applied changes read `../revision_20261122/REVISION_REPORT.md`, AUTHOR_RULING_DELIVERY_REPORT.md, CHAPTER2_REPAIR_REPORT.md, and FULL_FIGURE_AUDIT_REPORT.md. They describe different passes; the current source and active review govern.

## Remaining evidence and decisions

| Question | State and responsibility |
|---|---|
| 19-muscle flags/effects | ZCode investigation, then Ben decides. No model change authorized by this handoff. |
| Legacy 16.75% versus Dot’s 33.51% support mean | Open evidence question. Distinguish real recorded zeros from unused logging slots; keep the exact window and valid-sample count. The older ZCode report reproduces 16.75%, which does not prove its averaging rule was correct. |
| Cam pressure label | ZCode’s recovered summary distinguishes plain-target 269–507 kPa from required-envelope 275–518 kPa. Ben must choose the label-only repair or changed range. |
| Spiking presentation | Both reviewers scope November success to a standing fixture. There is no established disagreement about demonstrated walking equivalence: neither claims it. Ben decides presentation or authorization of new walking-controller code/tests. |
| Table 6.4 | Unapproved editorial question: which timing results help explain the tools’ practical benefit? Ben has not ruled that both benchmarks, their cell-count distinction, or an added explanation belong in the dissertation. Codex withdraws the requirement-like wording. ZCode should recommend retention, shortening, or omission using the advisor’s three questions. The saved records remain evidence, not a manuscript-retention requirement. |
| Bibliography | Full November 24 findings are included. Compare with current thesis.bib; several identity corrections were already applied. Do not count 25 historical flags as 25 remaining errors. Preserve the file’s bytes/encoding during any authorized edit. |
| Four demos / W2L knee anchor | Exact four-path manifest and the separate knee-anchor question remain open. Do not treat the source revision link alone as a verified file manifest. |

## Reproduction

Use `build_working.py` here with an installed pdflatex/BibTeX toolchain. It builds only the full dissertation in a fresh temporary directory and never replaces the submitted PDF. Use `render_open_review.py` here to rebuild the original proposal PDF (ReportLab and Windows fonts required). These tools use paths relative to their checked-out location. Figure postprocessors live in figure_audit; inspect them before regeneration because they write active exports. Historical crop inputs remain under each chapter’s Components folder.

GIT_HANDOFF_MANIFEST.json inventories the files proposed for this commit and their SHA-256 values. Local screenshots, old builds, archives, duplicate report aliases, and expanded scoring retrievals remain on EB475WS4 but are excluded by the local folder .gitignore files. Nothing was deleted. Git commits, pushes, Overleaf changes, and submission remain Ben’s actions.
