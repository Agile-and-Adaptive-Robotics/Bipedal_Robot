# Advisor feedback and scoring update — December 1, 2026

The live review adds 14 new ajh26 comment messages and one tracked replacement, all in Chapter 6. The active review now contains 76 open items. Stable items 76–90 keep the full messages, exact original passages, concrete Codex proposals, ZCode response availability, and approval states together. The prior 61 entries are preserved.

Ben explicitly said he has not read or edited the previous files. The new comments concern the live manuscript, not the unapplied November proposals. No proposal is recorded as approved, rejected, or tested by Ben. No manuscript source, figure, submission PDF, live comment, or tracked-change state was modified.

## Main decisions

Items 78–83 give one coordinated replacement for the unclear active-force comparison. Items 85–86 give one replacement defining the Python Thelen implementation and its prescribed-input comparison with OpenSim. These are proposed wording, not new experiments.

Items 88 and 90 distinguish omitting the Chapter 6 clearance/stance-fitting summaries from removing those studies throughout the dissertation. Appendix D, associated table/figure references, and the experiment records must not be silently deleted. The advisor’s scope objection is preserved verbatim; it is not treated as proof that the saved numerical results are false.

## Observed advisor events and rubric deductions

The 15 new events add -26: 14 comment deductions total −25 and the tracked replacement adds −1. The complete deduplicated ledger changes from 512 events / −677 to 527 events / -703. This is accumulated feedback accounting, not a dissertation quality score or an advisor-assigned numerical grade. Codex classifies severity under Ben’s rubric.

| Review ID | Date/time shown in Overleaf | Kind | Deduction | Issue |
|---|---|---|---:|---|
| 76 | 1 Dec, 8:28 am | replace | -1 | Review the advisor’s tracked transition before the fall |
| 77 | 1 Dec, 8:36 am | comment | -2 | Remove unexplained pose/contact detail from the main narrative |
| 78 | 1 Dec, 8:37 am | comment | -1 | Name the model and outcome in the force comparison |
| 79 | 1 Dec, 8:38 am | comment | -2 | Explain static optimization and remove supplied |
| 80 | 1 Dec, 8:39 am | comment | -2 | Identify both sides of the active-force comparison |
| 81 | 1 Dec, 8:40 am | comment | -1 | Make the author hold the inputs fixed |
| 82 | 1 Dec, 8:39 am | comment | -1 | Replace same physical directions with a defined coordinate mapping |
| 83 | 1 Dec, 8:40 am | comment | -2 | Replace the whole unclear force-method paragraph once |
| 84 | 1 Dec, 8:41 am | comment | -2 | Lead the force result with the equation change and measured error |
| 85 | 1 Dec, 8:52 am | comment | -2 | State where the compliant-tendon model was implemented |
| 86 | 1 Dec, 8:53 am | comment | -2 | Explain the input and reference of the three force tests |
| 87 | 1 Dec, 8:53 am | comment | -1 | Address the paragraph concern through the substantive scope decision |
| 88 | 1 Dec, 8:56 am | comment | -3 | Decide whether the muscle-substitution study belongs in the dissertation |
| 89 | 1 Dec, 8:53 am | comment | -1 | Identify the clearance threshold as a simulation criterion |
| 90 | 1 Dec, 8:57 am | comment | -3 | Decide the scope of the stance-fitting investigation |

Comment severity follows the existing rubric: −1 wording/clarification, −2 substantive revision, and −3 factual or interpretive concerns. The two −3 scope events concern presenting an insufficiently justified investigation; they do not establish that its computations are numerically false. Every separate message is preserved, including the two messages on the one-sentence-paragraph thread. The exact current paragraph has two sentences; that disagreement is recorded rather than rewriting the original to agree with the comment.

The new tracked change has no exposed platform UUID. Its stable identity fingerprints author, date/time, file, operation, original/replacement text, and original context. Character position 1380 is capture evidence, not its identity. It remains pending in Overleaf, and the local original sentence is unchanged.

## ML-assisted review and readiness

The existing implementation retrieves prior examples using sublinear TF-IDF and cosine similarity; a language-model reader makes the separate contextual judgment. The new ledger updates its evidence index. There is no new learned acceptance predictor, retraining claim, or accuracy claim. The pre-December-1 retrieval report excludes all new events, so earlier examples are not selected from the comments they are supposed to anticipate.

The November 25 exact-text recheck reopens 1 prior local judgment(s): NOV25-PASSAGE-11. It finds 0 stale prior judgments in that saved review. The reopened judgment concerns the existing passage, not the unreviewed proposed replacement.

The 7 distinct affected current paragraphs receive fresh contextual judgments. The original fall transition is 1/4 locally; the newly criticized explanatory/scope passages remain 0/4 pending a satisfactory revision or author scope decision. These are Codex readiness assessments, not advisor numerical grades. Every new replacement has proposal_readiness=null and remains unassessed. Older unaffected readiness records are carried forward without additional reward or penalty.

| Current local source line | New review IDs | Current-text local readiness | Reader question |
|---:|---|---:|---|
| 8 | 76 | 1/4 | How did behavior change when the supported model contacted the ground? |
| 70 | 77 | 0/4 | Why does the reader need each detail at this point in the account? |
| 79 | 78, 79, 80, 81, 82, 83 | 0/4 | What force is being predicted, on which model, with which inputs?; What did the static optimization estimate, and how were those estimates used?; Which two calculations and which reference are compared?; What quantities were held fixed between the two calculations?; Which coordinates were mapped before applying the prescribed motion?; Can a reader identify the output, two methods, reference, and fixed inputs from this paragraph? |
| 81 | 84 | 0/4 | What changed in the calculation, and how much did the reported force error change? |
| 83 | 85, 86 | 0/4 | What implementation did the author build, and in which environment?; What was prescribed, held fixed, and compared in the three tests? |
| 85 | 87, 88, 89 | 0/4 | Does this paragraph advance the tools argument, or introduce a separate scientific study?; What dissertation question does this study answer, and is the study adequately motivated?; Who set the threshold, and is it a scoring condition or a physical requirement? |
| 87 | 90 | 0/4 | What justified research question is answered by the fitting experiment? |

## Source checks, limits, and verification

All 14 new comment contexts match the current local Chapter 6 exactly. The tracked edit’s original paragraph matches locally; its live rendered paragraph includes the still-pending "However, t" replacement. The live Overview has one open-file group, 60-sns.tex, with 62 entries at capture. It grew from 48 entries: 13 new comment threads plus one tracked change. One thread has a second new advisor message, giving 14 comments and 15 scoring events.

The comparison and transient-validation scripts were read; no scientific simulation, optimization, or MATLAB replay was run. The force script’s referenced hunt_training/runs/ik_audit/fk_signs.json is missing from this checkout, so its saved coordinate signs have not been independently reverified. No sign change is proposed. The Figure 6.3 native-render identity and the distinctions between static active-force replay, compliant-tendon prescribed-motion testing, and closed-loop clearance tests are retained.

The historical campaign style-contract.md and BEN_TODO.md at the paths named in the old skill were absent, including a filename search under Dissertation Notes and Archive. The current dissertation skill, standing prose rules, historical-feedback README, newest digest, and existing review format were used. This missing historical context did not prevent the comment capture or scoring update.

Seven historical-review regression tests passed. The current manuscript review has no stale saved judgments. Its automated Results-opening scan is not an acceptance test for the new comments, which also concern section sequence, definitions, and scientific scope. The Chapter 2 author-reserved ethics argument remains excluded from advisor-style assessment. All unrelated passages remain unlabeled unless supported by an existing explicit review.

The rebuilt review PDF is checked separately for complete issue fields, original-text conservation, layout bounds, and visual readability. Manuscript/figure/submission hashes are compared with the pre-update snapshot. This report-only pass does not rebuild or replace the dissertation.

Final PDF verification: 98 pages, 76 complete items, and all 61 earlier entries preserved verbatim apart from sequence numbering. All 15 new issue pages keep the original passage, proposals, and approval state on the same page. New-page contact-sheet and full-size visual inspections found no clipping, overlapping text, or orphan approval fields. All 835 protected manuscript, figure, and submission files retain their pre-update hashes.


Author context update: all 42 Chapter 6 entries now include an explicit assessment against the three recurring advisor questions, with 41 captured highlights distinguished from comment scope. The original requested PDF has been updated, including the withdrawn 19-muscle rationale. The goal-first MyoConverter definition remains a pending proposal. These author instructions add no advisor events or approval points; the corpus remains 527 / −703. See revision_20261123/REVIEW_GUIDANCE_CHECKS.json and CONTEXT_AND_TOPIC_SENTENCES.md. The SSH cap of two connections is exhausted: hostname succeeded, the broad report transfer timed out, and no new remote report contents were read.
