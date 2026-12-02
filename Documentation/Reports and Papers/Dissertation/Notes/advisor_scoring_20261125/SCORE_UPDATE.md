# Advisor feedback and scoring update

All 26 new advisor comments have been added to the open review as stable items 50–75. The review now contains 61 open items. Each new entry keeps the complete advisor message, exact original passage, specific Codex proposal, ZCode response availability, and approval state together. No manuscript edit, live reply, comment resolution, or upload was made.

The most consequential new issue is the scientific basis of the rectus femoris path substitution (item 67). A separate source gap remains for the comparator underlying the 0.25 N result (item 73). The overview sequence (items 56, 61, and 64) needs one coordinated model-first reorganization, rather than repeated introductory material.

## Actual feedback events and rubric accounting

The capture adds 26 distinct messages by ajh26: -42 under Ben’s rubric. There are no new tracked edits in this capture; the visible deletion is dated November 20 and was not recounted. The complete historical corpus changes from 486 events / −635 to 512 events / -677. These totals measure accumulated feedback, not manuscript quality or an advisor-assigned grade. Severity is classified by Codex from the actual message and anchored passage.

| Review item | Message date/time | Deduction | Issue |
|---|---|---:|---|
| 50 | 24 Nov, 10:29 am | -1 | Name the earlier simulation program |
| 51 | 24 Nov, 10:29 am | -1 | Identify the circuits as neural models |
| 52 | 24 Nov, 10:31 am | -2 | Move the isolated RG/PF description beside its introduction |
| 53 | 24 Nov, 10:31 am | -2 | Remove an untested causal list from the fall transition |
| 54 | 24 Nov, 10:32 am | -1 | Repair the awkward causal sentence without retaining the speculation |
| 55 | 24 Nov, 10:32 am | -1 | Replace the unexplained common-clock phrase |
| 56 | 25 Nov, 1:51 pm | -2 | Lead the coupled-model section with the models and their purpose |
| 57 | 25 Nov, 1:17 pm | -3 | Correct the section heading about where the neural model runs |
| 58 | 24 Nov, 10:33 am | -2 | State why MuJoCo and SNS-Toolbox were coupled |
| 59 | 24 Nov, 10:33 am | -1 | Name the SNS controller at the signal exchange |
| 60 | 25 Nov, 1:18 pm | -1 | Remove unexplained emphasis from virtual harness |
| 61 | 25 Nov, 1:19 pm | -2 | Separate the overview from W2L controller architecture |
| 62 | 25 Nov, 1:20 pm | -1 | Replace anthropomorphic OpenSim attribution |
| 63 | 25 Nov, 1:20 pm | -1 | Replace the same source-attribution wording for SOLIDWORKS |
| 64 | 25 Nov, 1:53 pm | -2 | Replace procedural table uses with the question each model addresses |
| 65 | 25 Nov, 1:24 pm | -1 | Define MyoConverter at its first appearance |
| 66 | 25 Nov, 1:27 pm | -2 | Introduce the conversion errors as the reason for repairs |
| 67 | 25 Nov, 1:29 pm | -3 | Resolve the scientific justification for the rectus femoris path substitution |
| 68 | 25 Nov, 1:29 pm | -2 | Remove the detached moment-arm tutorial sentence |
| 69 | 25 Nov, 1:40 pm | -2 | Name the rerouted robot source as an OpenSim model before its filename |
| 70 | 25 Nov, 1:35 pm | -2 | Explain why disabled muscles were re-enabled |
| 71 | 25 Nov, 1:35 pm | -1 | Tie vastus medialis to the actual commanded route |
| 72 | 25 Nov, 1:36 pm | -1 | Replace the unexplained diagnostic label with its purpose and signals |
| 73 | 25 Nov, 1:36 pm | -2 | Identify the control used for the 0.25 N difference |
| 74 | 25 Nov, 1:38 pm | -1 | Use the established actuator length term |
| 75 | 25 Nov, 1:43 pm | -2 | Distinguish the CAD design purpose from the simulation purpose |

## Model and editorial judgments

The existing implementation is sublinear TF-IDF retrieval of historical word/phrase examples plus a separate language-model reading. It is not a trained predictor of acceptance, and no accuracy or quality improvement is claimed. The new ledger is automatically incorporated when review.py builds its retrieval index. No model architecture or decision thresholds were changed.

The exact current text is grouped into 15 distinct extractable passages, with 2 message-level heading judgments handled separately. The per-message record remains available. Current wording receives local readiness 0/4 for the substantive/factual issues and 1/4 for isolated clarification issues. Those are Codex judgments of passages explicitly criticized by the advisor. Every new proposed replacement is unassessed and awaiting Ben’s approval; none receives 3/4 or 4/4.

The pre-November-24 retrieval report excludes all new comments by event date. It supplies earlier examples for each new entry, avoiding self-retrieval as evidence that an earlier model anticipated the feedback. Similarity remains a prompt for reading, not an independently validated correctness test.

The prior-judgment recheck found 0 exact-text judgments reopened by later attributed feedback, and 94 old judgments whose passages have changed or disappeared. Stale judgments are not carried forward as passes. New feedback on revised wording is assessed in the new passage record even when an old exact-text judgment cannot match it. Chapter 2’s author-reserved ethics argument remains excluded from advisor-style assessment.

## Passage-level review

| Current source line | New review items | Readiness of current wording | Reader question |
|---:|---|---:|---|
| 4 | 50, 51 | 1/4 | Which implementation required slow simulation and manual tuning?; What kind of circuit do these tools construct? |
| 24 | 52 | 0/4 | What was coupled in the original experiment, and what happened when it was released? |
| 26 | 53, 54, 55 | 0/4 | What did the failed experiment establish, and what remained unknown?; Does the transition identify a demonstrated cause or an unresolved research question?; What measurements are needed to compare neural and mechanical changes? |
| 30 | 58, 59 | 0/4 | What experiment becomes possible by coupling the two simulators?; What sends commands, and what receives the returned sensory signals? |
| 32 | 60 | 1/4 | What forces does the virtual harness apply? |
| 34 | 61 | 0/4 | Why does this paragraph follow the preceding one, and which model is being introduced? |
| 36 | 62 | 1/4 | Which reference model did the author use, and in which software? |
| 38 | 63 | 1/4 | What geometry came from the assembly, and what did the author do with it? |
| 47 | 64 | 0/4 | What distinct comparison does each model contribute? |
| 68 | 65, 66 | 0/4 | What is MyoConverter, and what did it convert?; What was wrong after conversion, and what did the author correct? |
| 70 | 67, 68 | 0/4 | Why was another muscle's point appropriate, and what evidence distinguishes a repair from an approximation?; What did this particular repair change? |
| 91 | 69, 70, 71 | 0/4 | What was developed before the attachments were moved?; Which model configuration required those muscles, and which one was commanded?; Why is vastus medialis named here? |
| 93 | 72, 73 | 0/4 | What crossed the interface, and what did the test establish?; What differed between the two force traces, and what remained fixed? |
| 102 | 74 | 1/4 | Which actuator length enters this force model? |
| 108 | 75 | 0/4 | Why was the CAD geometry imported into a simulator? |

## Verification and limits

All 26 captured contexts match the current local Chapter 6 source exactly. All platform message IDs are unique and survive deduplication in the full historical ledger. Re-running the scorer does not add another deduction. The regression suite checks event reuse, stale/reopened judgments, results openings, evidence prompts, and the reserved ethics section.

The rule-based Results-opening scan produces zero flags for Chapters 6–7 in this draft. That does not contradict or dismiss the 26 new criticisms: several concern section sequence, specific definitions, and scientific justification outside that scan’s coverage. The full-manuscript output retains every unassessed passage as unlabeled. No acceptance rate, predictive accuracy, or blanket manuscript pass is reported.

Evidence files: LIVE_ANCHORS.json in advisor_feedback_20261125; CLASSIFIER_RESULTS.json, PASSAGE_REVIEW.json, MESSAGE_READINESS.json, PRIOR_JUDGMENTS_RECHECK.json, CURRENT_MANUSCRIPT_REVIEW.json, and PRE_NOV24_RETRIEVAL.json in advisor_scoring_20261125.
