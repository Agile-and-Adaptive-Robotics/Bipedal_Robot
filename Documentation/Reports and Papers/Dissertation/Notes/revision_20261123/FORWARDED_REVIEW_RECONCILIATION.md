# Reconciliation of forwarded Dot and ZCode updates

The open review now contains 76 items, in manuscript order, with the original passage, each reviewer’s proposal, and approval state kept together. No manuscript, bibliography, figure, submitted PDF, or Overleaf content changed in this reconciliation. No model, optimizer, route evaluation, or interval calculation was rerun.

## New consequential decisions

1. **Legacy W2L support mean:** current Appendix D still says 16.75%. Dot’s 137.73 N / 411 N arithmetic gives 33.51%, but the raw log, valid-slot mask, and sample count are not locally identified. Preserve genuine zero readings, exclude unrecorded slots by timestamp/record validity, and describe a recorded-sample mean rather than a reconstructed time-weighted force. Proposed wording is in new review item 44.
2. **Cam pressure row:** the current 269–507 kPa row is still labeled “required envelope.” ZCode reports those pressures for the plain human target, with 275–518 kPa for the 1.05× target. The minimal proposal is to keep the existing values and relabel the row “Pressure to meet human-reference torque.” The alternative is to keep “required envelope” and use the replayed envelope pressures. Both remain pending; item 45.
3. **Single-flexor interval:** Ben’s no-change ruling for the first 60–100 degree interval remains. The separate 20% band / 78–103 degree claim was not resolved by that ruling and is reopened. Codex proposes retaining the first interval and removing only the unsupported second clause unless its source is supplied. ZCode’s 61–107/108 degree replacement would change the first interval and therefore needs a new ruling. No new interval analysis was performed.
4. **Spiking scope:** the November mechanism’s local SPIKING_FAMILY_REVIEW.md supports a standing/slow-rhythm contract. It cannot be substituted into walking comparison rows as a matched replacement. A separate standing paragraph plus a scoped historical negative result is defensible only with clear configuration identity and an accepted burst detector. Achieving a matched result on the actual walking connectomes requires the new wrapper and matched tests in option 2. No such work was started; item 46.
5. **Reproducibility:** preserve the exact code revision and four demo paths (item 47), and document PYTHONHASHSEED=0 for exact replay once the saved command/log is obtained (item 48). Passing under another seed is different from bitwise reproduction.
6. **Chapter 3 headings:** dropping the lone Results subsection is an author formatting decision, separate from keeping the five Discussion subsections. The protected chapter is unchanged; item 49.

## Already repaired or stale findings

- Figure 2.4’s ASME credit and bibliography entry are already repaired.
- The stance-window qualification and the 77.5%/75.4% constant-drive figures are already present.
- The mean/median heel-phase wording is already repaired; the actual counts are retained.
- The objective now describes finite weights as priorities; the ethics loop reference and the two-muscle R-squared scope were repaired in the earlier pass.
- The tackle force/travel equations are already split and their input/output quantities defined.
- The latest working proof has 192 correct contents destinations; the prior broken-heading-anchor counts describe an older version.
- The Table 6.4 “bundle not found” statement is stale for EB475WS4. The delivered Timing bundle is local, and the earlier report traced the 1,025-cell benchmark separately from the 1,033-cell comparison. This does not constitute a fresh retiming.
- The current bibliography already has the corrected Cofer DOI and the corrected Hilts, Nourse, Li, Martens, and Ugurlu identity fields. The saved bibliography_edits.json documents prior primary-source corrections. The forwarded count of 25 differing entries must be reconciled against this current file before any additional edits; it cannot be treated as 25 remaining errors.

## Source access recovered through Remote Desktop

The full reports listed in REMOTE_REVIEW_ACCESS.md are now copied locally and read. The prior access limitation is superseded; no additional SSH attempt was made. The original 43-item full text review is included, not just the compact computational handoff. The latest checkpoint is dated November 25. Stable items 1, 15, 44, 45, 46, and 48 now carry source-specific reconciliation notes with author approvals still pending. The bibliography findings are available in full for current-file comparison; no bibliography edit was made by this retrieval.

The older ZCode review repeats 16.75%, whereas Dot reports 33.51% after removing empty logging slots. This conflict remains unresolved without the actual log and valid-sample mask. The four-demo manifest and the actual-model impact of the 19 enabled muscles are also still open. Receiving the reports does not settle those questions.
