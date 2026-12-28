# ZCode handoff to Codex and the next session (December 15, final submission pass)

Working draft: Codex's December 15 revised source. No Overleaf access was used. Ben's captured
comments and tracked changes (`Overleaf_Review\Review.html`, `Terminology.csv`) were the
authority for wording. The dissertation was read from the abstract through Appendix F.

## 1. Deliverables

| Item | Location |
|---|---|
| Revised source directory | [ZCode_Integration\src](src/) |
| Compiled PDF, 402 pages | [Bolen-ZCode-Review.pdf](Bolen-ZCode-Review.pdf) |
| Complete source ZIP | [Bolen-ZCode-Source.zip](Bolen-ZCode-Source.zip) |
| Per-file diffs against Codex's source | [Changes](Changes/) |
| Build log | [Changes\main.log](Changes/main.log) |
| Codex's source, unchanged | [Editorial_Revision\src](../Editorial_Revision/src/) |
| Codex's handoff | [ZCODE_HANDOFF.md](../Overleaf_Review/ZCODE_HANDOFF.md) |

Scratch, disposable: `D:\temp\Dec15_zcode\` (build directory, a `Figures` junction used by the
build, and the scan, edit, zip, and render scripts). `ZCode_Integration\` is outside the
repository. The only repository file changed is this handoff at the repo root, uncommitted.

## 2. Build

pdflatex, bibtex, pdflatex x3 (MiKTeX, easteregg2). 402 PDF pages, nine more than Codex's 393,
from the six connectome figures. Zero errors, zero undefined references or citations, zero
overfull boxes. The abstract is still one page (Dedication remains on page ii).

## 3. Abstract (Ben's text, verbatim)

Ben supplied the complete abstract and ruled that it goes in word for word. It is applied
exactly as he wrote it. The first eight sentences are unchanged. The last three now read:
Finally, I combined high-fidelity biomechanical models with neural models to create novel
neuromechanical models. To do this, I developed tools to convert models, draw functional
connectomes, demonstrate reflex pathways, run inverse kinematics, analytically solve for
timing and coordination, and efficiently run parameter optimization algorithms. Researchers
can use these tools and models to evaluate changes in neural connections and actuator
geometry before modifying a physical robot.

Do not reword it. The abstract is one page, with no numbers.

## 4. Changes made (8 files)

**Chapter 6, `60-sns.tex`.** Every bare "controller" for a neural model is now "SNS" or "neural
controller" (section titles, short captions, table headers, Table 6.2, Table 6.3 caption).
"Opposing muscles" is "antagonistic muscles" (Ben's tracked change). Applied Ben's open
comments: SNS-Toolbox coupling attributed to Nourse (comment 5); "specific section" now points
to Section 2.4 (comment 19); one sentence on why an RC-circuit neuron makes the conductance
calculation possible (comment 24); SNS-Simscape purpose and "easier to draw" sentence (69, 70);
the Build button named by its label, "Build Simulink model" (35); blocks "adapt the
conductance-based equations of SNS-Toolbox" (34); Numba compile named as a speed-up (38);
models also validate the tools (47); connectome figure references added beside Table 6.2 (40);
Simscape Multibody named in the demonstration paragraph (78); Table 6.4 row "Replay of recorded
excitation" (89); a new Discussion paragraph stating that the tools work together (91); the
audience sentence for computational neuroscientists and biomechanists (97). "Required moment" and
"moments at the ankles" in Chapter 7 are "torque" (comment 27). "Sensory pathway" in the two
sentences of Section 6.5.1 is "synapse connection" (Ben's instruction). Two short paragraphs were
merged.

**Chapter 7, `70-overall.tex`.** 18 bare "controller" uses replaced; "link geometry" is
"linkage geometry"; the SADb future-work paragraph now opens with the proposal and moves the
Bubble map to its own thought (advisor precedent of December 1); two short paragraphs merged.

**Chapter 8, `80-conclusion.tex`.** Two bare "controller" uses replaced.

**Appendix B, `93-AppendixB.tex`.** Removed a sentence that repeated the bone-figure
description; two straight-quote apostrophes replaced.

**Appendix D, `95-AppendixD.tex`.** Eight bare "controller" uses replaced; the stale roadmap
sentence corrected (it said the final section covers sensory inputs).

**Appendix E, `96-AppendixE.tex`.** All "Check ..." cells in the three program tables now name
what each program measures (Table E.4, Table E.5, Table E.6), from the header comments of the
programs. "In the interface check" is "interface test". Four bare "controller" uses replaced.
Two short paragraphs merged; one roadmap sentence and one cross-reference added. A paragraph and
a figure for the robot2372 connectome added at the end of Section E.1.11.

**Appendix F, `97-AppendixF.tex`.** Ten bare "controller" uses replaced; "pneumatic artificial
muscles (BPAs)" is "braided pneumatic actuators (BPAs)"; "root mean square" hyphenated; four
two-sentence paragraphs completed or merged; a new last section, F.8 "Connections of the Neural
Controllers", with five figure pairs.

## 5. Connectomes (Ben: "write the prose ... Codex will insert")

Prose and figure environments are written and the twelve PDFs are already staged in `src\figs\`
(`connectome_w2lvar_A/B.pdf`, `connectome_s3k_A/B.pdf`, `connectome_syn6_A/B.pdf`,
`connectome_biw2lvar_A/B.pdf`, `connectome_aarl_A/B.pdf` in `97-AppendixF`;
`connectome_robot2372_A/B.pdf` in `96-AppendixE`). Sources: `Dec14_Review\Chapter6_Final\
Research\Connectomes\`. Each pair is one figure, panels stacked, captions in the chapter's
(A)/(B) style. The wiring statements follow the netdata README and its per-model notes.

**Verify before upload:** captions and prose against the drawings (Ben stopped the drawing
analysis to save time); the symbol convention sentence (open triangles, filled circles); the
Renshaw statement for BiW2Lvar+; that the robot2372 drawing is the reduced-lift trial and the
AARL drawing is the knee example. **Neuron and synapse counts were not added:** the saved records
disagree by configuration (s3k 410 versus 420; BiW2Lvar+ 1,025 versus 1,029), and Ben's comment
55 asks for counts that agree.

## 6. Figure work for Codex (Ben: "Figure work is Codex's work list")

1. Figure 6.8 (robot routes): remove panel (C) (Ben's comment 66, "like Alex already told me");
   fix panel (A) rendering (comment 65). Not done. If (C) goes, drop its two caption sentences
   and the unused label `fig:sns_robot_routes_selected` (nothing references it).
2. Comment 92: show all muscle sites in a table and keep the graph of the select few.
3. The six connectome pairs above: placement, page budget, captions.

## 7. Ben's captured comments still open

- 96 (independent balance with W2L under a sagittal guide): text keeps "Both tests retained
  lateral assistance". Ben's note starts "Need to check"; AGENTS.md says no harness-free walking
  is on record.
- 63 (s3k paragraph in Chapter 6, "leaning towards delete"): kept.
- 99, 101, 102 (Appendix F: the AnimatLab parameter set mentioned once; "unnecessary comment?";
  the plus sign in Table F2): unchanged.
- 85 and 84 (Thelen versus Millard, 33 percent of optimal fiber length): Codex's text already
  states the amplitude as 33 percent of optimal fiber length and cites Thelen for the files.

## 8. Edits I would make in the abstract through Chapter 5 and the glossary (not applied)

Ben ruled these chapters are notes only. Chapter 3 is protected.

- **Chapter 4, line 664, stale claim.** "Incorporation of these redesigned routes into the
  converted neuromechanical models remains future work." Chapter 6 now uses the flexor and cam
  extensor pressure--torque relations in the AARL biped model. Highest-value fix in this list.
- **Bare "controller" (Ben's rule), 20 places:** Chapter 1 lines 20, 22, 60; Chapter 2 lines 90,
  173, 246 (195 and 238 describe others' work); Chapter 4 line 770; Chapter 5 lines 40, 52, 58,
  62, 86, 90; glossary lines 33 to 37 and 124.
- **Chapter 1, line 60:** the rhetorical question before Chapter 6 could be a statement.
- **Chapter 2:** one-sentence paragraphs at lines 12, 47, 209, 290 and the five one-sentence tool
  paragraphs at 256 to 264 (an itemized list would read better); the long Kengoro sentence at
  line 8; "looked at" at line 60; passive voice at 90 and 114; "force-length-pressure" hyphenation
  at 60 to 62; "links" at line 102 is a four-bar mechanism term and should stay.
- **Chapter 4:** "$0 \deg$" and "$6 \, \text{ft}$" at line 31 against the `\ang` and unit
  convention; citation used as a noun at line 33; passive voice at lines 61, 63, 102; `l_{620}`
  defined under Equation 4.4 but absent from it (line 81); "shifted to the right" (line 541)
  should name the direction in words; tense mix "exceeded" (703) and "meet or exceed" (705);
  "Eq.~\ref" versus `\eqref` throughout; two-sentence paragraphs at 307, 502, 537.
- **Chapter 5:** two-sentence paragraphs at lines 48, 116, 120, 122; the insect load-feedback
  examples (line 82) carry no citations.
- **Citations that may be missing (assumed valid otherwise):** Chapter 1 line 32 (placement
  optimization, could cite Morrow 2020); Chapter 2 line 31 (the "no technology yet combines"
  claim); Chapter 4 line 249 (`fzero`, could cite the MATLAB reference already used).

## 9. Decisions for Ben

1. "AARL biped model" (40 uses, Codex's term) or "AARL bipedal robot model" (Ben's tracked
   change of 12:27). Left as Codex wrote it.
2. "Link" (Ben: use "linkage") versus Codex's "limb segment" for a moving body. Left as "limb
   segment"; only "link geometry" became "linkage geometry".
3. "Sensory pathway" to "synapse connection": applied only in Section 6.5.1. Seven more uses
   remain in Chapter 6 and Appendix F.
4. Sentences I added for Ben to approve: RC-circuit sentence (6.2.2.2), "Drawing a circuit as
   connected blocks..." (6.2.2.3), "The tests also show that the tools work together..."
   paragraph (6.4), the audience sentence (6.5.1), "The models also tested the tools against one
   another..." (6.2.3).
5. The banned-word list Ben did not recognize (delve, crucial, "it is important to note", the
   moreover chain, landscape) comes from the October style contract, not from Ben. No text was
   changed on its basis; none of those words occur in Chapters 6 to 8 or Appendices E and F. The
   contract file is no longer at the path AGENTS.md cites.
