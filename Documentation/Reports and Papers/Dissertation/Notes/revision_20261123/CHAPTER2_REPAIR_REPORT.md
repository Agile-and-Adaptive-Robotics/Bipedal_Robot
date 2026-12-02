# Chapter 2 figure and caption repairs

Latest full working PDF: `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Notes\revision_20261123\WORKING_DISSERTATION.pdf` (360 pages). This includes the four-page glossary and the confirmed W2L108 correction. Both submission PDFs and live Overleaf remain unchanged.

| Printed page | Element | Source line | Applied change |
|---|---|---|---|
| 15 | Figure 2.2 | `Final/chapters/15-background.tex:39` | Removed the two caption citations. All 15 arrowheads enlarged by 1.75 with their tips fixed; other artwork and labels unchanged. |
| 17 | Figure 2.3 | `Final/chapters/15-background.tex:52` | Added the exact same-uninflated-length statement; alt text agrees. |
| 25 | Figure 2.7 | `Final/chapters/15-background.tex:149` | Caption now says muscle paths, identifies (A, B) as muscle routing paths on the skeleton in posterior view, and explicitly names human/robot columns. Four torque-panel titles use uniform Arial Bold, measured at 10.685 pt in the delivered PDF. |
| 29, 32 | Figures 2.9 and 2.11 | `Final/chapters/15-background.tex:216` | Removed all surrounding source-article content from both active PDFs. Each contains only the original embedded circuit image and its placement; its compressed bytes and rendered pixels are unchanged. Captions remain credited and clear of the diagrams. |
| 39 | Figure 2.13 | `Final/chapters/15-background.tex:280` | Removed the last sentence denying gait evidence and removed that assertion from alt text. Retained the footage credit and restoration/colorization disclosure. |

## Why the graduate-school copy differs

The official Friday PDF visibly exposes surrounding article text in Figure 2.9 and article table/caption/body text in Figure 2.11. Its Di Russo Form bounding box extends from approximately −46.6 to 387.1 points horizontally and −224.5 to 566.0 vertically, whereas the local figure container is confined to 342.86 × 337.17 points. The source PDFs retained article content outside their displayed crop. The records establish the clipping/export difference, but not which export or processing step introduced it. File modification metadata alone does not establish who caused it.

This is analogous to retaining cropped-out image material: the visible crop is not deletion. The new assets remove all article streams and wrapper forms, retaining only the exact embedded circuit image, its color space, and its placement. No redraw or lossy re-encoding was used. Both assets render pixel-identically to their previous local versions. These clean assets no longer depend on an outer article crop to hide the unwanted material.

## Verification

The complete dissertation rebuilt successfully through pdflatex/BibTeX and repeated passes, with no errors, missing figures, undefined references, or layout warnings. All 192 contents links match their printed pages. All 13 Chapter 2 figure pages were rendered for visual review, with individual inspection of the affected pages. Figure 2.9 has 15.85 pt and Figure 2.11 has 12.51 pt between the embedded image bounds and the caption. All four Figure 2.7 panel titles measure 10.685 pt at final placement. This report distinguishes build checks from visual inspection.

Evidence: CHAPTER2_REPAIRS_CHECK.json, CONNECTOME_CLEAN_EXPORT_CHECK.json, and CONNECTOME_CLIPPING_EVIDENCE.json. The active regeneration pipeline is `Figures/15-background/Components/revision_sources/ch2_export_repair/generate_ch2_figures.py`; preserved inputs and its manifest are alongside it.

## Dot continuation

Open the dot profile on EB475WS4, under Computers select this computer and Allow / Allow access, then keep the computer online with the ChatGPT app open. Ask Dot to continue the existing dissertation task on EB475WS4 and read DOT_DISSERTATION_HANDOFF.md in this folder. Supply the task name or link. A new task does not automatically receive this full conversation. No fixed schedule is required for continuing an assigned task.

Official instructions: https://learn.chatgpt.com/docs/dots/computers-and-apps and https://learn.chatgpt.com/docs/dots/tasks-and-memory .