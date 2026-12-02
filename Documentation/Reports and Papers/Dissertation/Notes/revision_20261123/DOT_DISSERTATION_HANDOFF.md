# Dissertation continuation on EB475WS4

Work on EB475WS4 in D:\Github\Bipedal_Robot. Run hostname first. Read the EB475WS4 bullet and dissertation rules in AGENTS.md, the dissertation skill, and its style contract. Preserve the dirty working tree; no reset, commits, or pushes.

## Current source and output

- Main source: D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Final\main.tex
- Chapters: the adjacent chapters folder. The included 09-glossary.tex is active after the List of Figures; it occupies four Roman-numbered pages.
- Figures: sibling Figures chapter roots. Components contains generators and preserved inputs.
- Latest full working PDF: D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Notes\revision_20261123\WORKING_DISSERTATION.pdf
- Current open review: UNRESOLVED_PROPOSED_CHANGES.md and .pdf in this folder, 28 items ordered by manuscript appearance. Each retains the original review ID and full original text, Codex proposal, ZCode proposal, and approval state. No pending numerical or published-chapter proposal is approved merely because it appears here.

## Submission boundaries

The official Friday submission is C:\Users\Ben Bolen\Downloads\Bolen submission 11-21-26.pdf (353 pages; SHA df04ca72089d7de7efde1bd2552412a64920f4eb1e6928de5f685c1f23f1f765). The later 356-page ETD revision is preserved under Archive/etd_submission and at the dissertation root. Neither is to be silently overwritten. Do not upload to Overleaf or ProQuest without a new instruction. Do not treat the provisional November 20 reconstruction as the official submission.

## Approved Chapter 2 repairs in this pass

- Figure 2.2: remove both caption citations; this is original artwork. Increase all 15 arrowheads by 1.75, with tips and other vector operators unchanged.
- Figure 2.3: explicitly state that both BPAs have the same uninflated length.
- Figure 2.7: identify the left column as human and the right column as robot; say muscle paths and “(A, B) Muscle routing paths on the skeleton, posterior view.” Its four torque-panel titles are uniform Arial Bold at 10.685 pt in the final PDF.
- Cat treadmill caption: remove the last sentence denying gait evidence; remove that assertion from the alt text too. Retain the restoration/colorization disclosure and the ethics argument.
- Figures 2.9 and 2.11: clean exports preserve the exact embedded circuit images and their placement but remove all surrounding article content. The prior PDFs contain hidden article material outside the intended crop; the official submission exposes it. Do not restore the clipping wrappers.
- Generator: Figures/15-background/Components/revision_sources/ch2_export_repair/generate_ch2_figures.py. Original assets and regeneration manifest are alongside it. Do not rerun the old PPTX export directly over active assets without applying the approved postprocessor.

## Work to continue

Apply Ben’s new specific instructions and previously approved changes. For unapproved items, prepare concrete replacements and evidence, and keep their approval state pending. Preserve all recorded measurements, trial assignments, 60% training/57% validation reductions, the finalized abstract, and the Chapter 2 ethics position unless Ben specifically changes them.

A clean compile does not establish visual quality. Build the full dissertation with MiKTeX and BibTeX, inspect every affected figure page at actual size, and check captions against the artwork. In particular, inspect the connectomes for escaped article text, caption overlap, cropped paths, and panel mismatches. Make the visual inspection refer to the actual output file handed to Ben. Return the full working PDF, source changes, and concise remaining decisions. Never deliver standalone chapter packets.

## Build

The latest build driver is D:\Github\Bipedal_Robot\tmp\dissertation_revision_20261122\build_ch2_caption_repairs.py. It uses D:\MiKTeX\miktex\bin\x64\pdflatex.exe and bibtex with absolute bibliography search paths, outputs under D:\temp\dissertation_revision_20261122\build_ch2_caption_repairs. Full protocol and local Python paths are in AGENTS.md. Do not rewrite thesis.bib in default encoding.

Final checks and source-line evidence for this pass: CHAPTER2_REPAIR_REPORT.md and CHAPTER2_REPAIRS_CHECK.json.

## Completed full figure audit

The latest working full PDF is WORKING_DISSERTATION.pdf, 360 pages. Read FULL_FIGURE_AUDIT_REPORT.md and figure_audit/FINAL_FIGURE_AUDIT_CHECK.json before changing artwork. Five additional crop assets were cleaned (Figure 2.5 human/robot sources, Deng 2.10, and C4/C5); their original sources are in chapter Components/crop_cleanup. Do not reintroduce excluded panels or article text. Figure 4.11 has 4 pt extra top clearance; C2 tick text drops redundant zeros without changing values; Figure 6.12 now includes cad_supported.pdf with bold parenthesized vector headings. The native PNG remains preserved. Output PDF version is 1.7 to match the included assets. Use the saved crop/detail postprocessors after source exports. The official submission PDFs and live Overleaf remain unchanged.

## Forwarded Dot/ZCode findings reconciled

Read FORWARDED_REVIEW_RECONCILIATION.md before acting on the latest updates. Open review is now 35 items. Legacy support 16.75% vs reported 33.51%, cam pressure-label scope, spiking scope, burst detector, hash seed and demo provenance remain pending. Original review item 1 is reopened ONLY for the 20% band/78–103 degree clause; the first 60–100 degree interval remains unchanged by Ben’s ruling. Current bibliography already contains repairs to the six named mixed entries; compare the full new findings table to the current file before reapplying stale corrections. No new scientific result, figure replacement, bibliography edit, or manuscript change was applied in this reconciliation.


## New advisor comments captured November 25

The live Overleaf Overview contains 26 new ajh26 messages from November 24–25, all anchored to 60-sns.tex. Full messages, exact selected text, and visible source context are saved in Notes/advisor_feedback_20261125/LIVE_ANCHORS.json. All contexts match the current local source. The active review now has 61 open items, with stable new IDs 50–75 in manuscript order. It preserves complete original passages, concrete Codex proposals, unavailable/new ZCode responses as pending, and explicit author approval states. The scientific rectus-femoris point substitution (67) and the unnamed 0.25 N comparator (73) remain evidence-dependent.

No manuscript, live comment, figure, submission PDF, or Overleaf source was changed in this pass. The historical feedback ledger adds 26 events / −42 under Ben’s rubric, bringing the complete corpus to 512 / −677. These are reviewer severity classifications of actual feedback, not advisor-assigned grades. Current criticized passages are reviewed separately from their unapplied, unassessed replacements. Read Notes/advisor_scoring_20261125/SCORE_UPDATE.md before interpreting any number as readiness. Seven historical-review regression tests passed.


## Current review update — December 1

The active unresolved review now contains 76 items. New stable IDs 76–90 capture 14 December 1 ajh26 messages plus one tracked replacement (T → However, t). Ben has not read or edited the prior review files, so all prior pending approvals remain pending. Full capture: Notes/advisor_feedback_20261201/LIVE_ANCHORS.json. Scoring: Notes/advisor_scoring_20261201/SCORE_UPDATE.md, 15 new events / −26; total 527 / −703, not an advisor grade. The original live/local passages, proposals, and ZCode availability remain together in each item.

Force-method items 78–83 share a single paragraph replacement. Thelen items 85–86 share one implementation/test replacement. Items 88 and 90 require Ben’s decision on main-text-only omission versus removing the experiments throughout the dissertation; do not silently remove Appendix D, tables, figures, or references. The previous 61-item report and PDF are preserved in Archive/review_before_20261201. Manuscript, figures, official PDFs, Overleaf comments, and tracked-change decisions are unchanged.


## Author correction: disabled-muscle authorization

Ben says he did not authorize re-enabling the 19 disabled muscles. The proposed test-specific justification in stable item 70 (display point 50) is withdrawn, as is item 71’s "author-required fact" attribution. The September preparation script unconditionally flips false appliesForce flags to true; its explanatory comment is an assumption, not authorization. Investigate intended disables and the actual generated/trial model before claiming necessity or changing any model. This correction changes the review only and adds no advisor-score event.


## Highlight, scope, and topic-sentence update

Use the original UNRESOLVED_PROPOSED_CHANGES.pdf again; no corrected-suffix delivery. The 41 captured advisor items now expose exact highlight and comment scope, and all 42 Chapter 6 items have a three-question assessment. The first page prints the three advisor questions. MyoConverter item 65 has a pending goal-first definition; CONTEXT_AND_TOPIC_SENTENCES.md records the recurrent definition failure and its evidence limits. REMOTE_REVIEW_ACCESS.md records two SSH connections: hostname succeeded, broad report-copy timed out. No further SSH attempts or new remote-document reading occurred. No manuscript/model changes or new advisor-score events.
Do not regenerate the current review from the dated add/reconciliation scripts: they would discard later author corrections and highlight/scope fields. The current Markdown is canonical; render_open_review.py builds its PDF.
The user-authorized cap of two SSH connections is exhausted. Do not attempt additional SSH retrieval without a new explicit request from Ben.


## Remote report recovery — December 1

The previous unread/missing-remote-report state is superseded. Existing RDP redirected drives delivered 16 small files to C:\Users\Ben Bolen\Dissertation_Handoff\ZCode_RDP_Reports; the full independent text review, merged 43-item review, manifest, November 25 checkpoint, bibliography findings, and MATLAB/spiking summaries were read. No further SSH attempt. See REMOTE_REVIEW_ACCESS.md and the received TRANSFER_MANIFEST.json. Six stable review items have additional source reconciliation, with original passages and pending author approvals preserved. No manuscript/model change, new simulation, or advisor-score event. Legacy support disagreement remains unresolved; November standing evidence is not a matched walking replacement.


## Git handoff preparation

Start at ZCODE_HANDOFF.md. The canonical proposal MD/PDF and structured entries are included with current working sources, one full working proof, original advisor anchors, selected scoring records, and full small ZCode reports. Duplicate aliases, screenshots, archives, and generated retrieval expansions stay local under explicit folder ignore rules. The effects of enabling 19 muscles are assigned to ZCode by Ben; Codex does not investigate or change that model. The earlier spiking-disagreement wording is corrected: both reviewers scope November evidence to standing. Original passages and pending approvals are preserved. No commit or push by Codex.


## Benchmark recommendation corrected

Ben identified that “keep the 1,025-cell and 1,033-cell benchmarks separate” could be mistaken for an author requirement. That requirement-like wording is withdrawn from the handoff and stable item 15 (display 56). The handoff explicitly distinguishes Ben’s rulings from unapproved Codex recommendations. The importance test now precedes any recommendation to add explanation or retain both benchmark accounts. The full original passages and ZCode’s proposed clauses remain recorded. A shorter secondary-performance sentence is only a pending candidate, and omission remains an open choice. No manuscript/model change or advisor-score event.
