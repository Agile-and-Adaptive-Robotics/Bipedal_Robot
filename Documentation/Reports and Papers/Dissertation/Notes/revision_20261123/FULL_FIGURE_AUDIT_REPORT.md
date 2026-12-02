# Full-manuscript figure audit

**Result:** five additional cropped assets contained genuine surplus; they are now clean. Figure 4.11 gained top clearance, Figure C2’s touching tick labels were reformatted without changing values, and Figure 6.12’s headings now follow the panel style. No new data, fitting, or simulation was introduced. No additional caption overlap was found in the reviewed final figure pages.

**Latest full working dissertation:** `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Notes\revision_20261123\WORKING_DISSERTATION.pdf` — **360 pages**, SHA-256 `13fb56a9c42635af0c02c42ca0751c1c1e672bb60645623d5a41ead5cd809f74`. Both submission PDFs and live Overleaf remain unchanged.

| Printed page | Source and line | Existing issue | Applied action | Evidence/status |
|---|---|---|---|---|
| 23 | `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Final\chapters\15-background.tex:124` | Figure 2.5(B, C): the separate model crops retained the other model outside the page. | Removed the surplus from both active assets; retained the exact visible crop at 600 dpi. | Expanded-bounds exposure; zero changed pixels in the 600 dpi comparison. |
| 31 | `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Final\chapters\15-background.tex:199` | Figure 2.10: a source-article sentence remained below the displayed crop. | Removed the source-article content from the active PDF. | Off-page text extraction and unclipped diagnostic; 600 dpi pixel comparison exact. |
| 109 | `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Final\chapters\30-torque.tex:624` | Figure 4.11: panel-letter font bounds crossed the top of the page. | Added 4 pt of top whitespace; retained the original content streams. | Before/after page-box record; full-page rendered review. |
| 164 | `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Final\chapters\60-sns.tex:284` | Figure 6.12: native A/B headings lacked the house parentheses and bold style. | Preserved the native render; added vector “(A) Sagittal view” and “(B) Oblique view” headings. | Final printed font size 10.76 pt; original PNG preserved. |
| 256 | `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Final\chapters\94-AppendixC.tex:348` | Figure C2: the 0.00 and 0.15 tick labels ran together. | Display −0.20 as −0.2 and 0.00 as 0; retain 0.15, all tick centers, and all original plot paths. | 12 label placements; exact numeric values preserved; original vector-path conservation check. |
| 264–265 | `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Final\chapters\94-AppendixC.tex:432` | Figures C4/C5: each split figure retained panels intended for the other page. | Removed excluded panels from both active files, leaving only each intended panel set and its existing legend. | Unclipped diagnostics exposed the extra panels; clean 600 dpi exports match the prior visible pages pixel-for-pixel. |
| All | `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Final\main.tex:1` | PDF 1.7 assets were included in a PDF 1.5 output, producing compatibility warnings. | Match the full output to PDF 1.7; warning detection now includes lower-case pdfTeX warnings. | Final log: no errors, warnings, undefined references, missing graphics, or layout warnings. |

## Audit coverage

- All **80 active graphic assets** were inventoried from current includegraphics calls: 71 PDFs and nine other images. EPS inputs were checked through the actual converted PDF used for inclusion.
- All **71 PDF assets** were examined in disposable forensic copies with page and Form bounds expanded and clipping operators disabled. Text, images, and visible vector paths outside the intended page were inspected. After cleanup there are no such visible extras. Oversized resource bounds and one completely transparent frame were distinguished from actual surplus.
- All **72 figure numbers and 74 figure pages/captions** were represented in the rendered review. One additional table page was included in the initial candidate set because its caption referred to Figure 4.7; it is excluded from the final figure count. The overview review covered the complete manuscript, with individual readable renders for repaired and flagged pages. The seven newly affected figure pages were re-inspected in the final rebuilt PDF.
- The existing Chapter 2 circuit cleanup remains intact. The five additional cleanup outputs were compared at 600 dpi and match their previous visible pages exactly, channel for channel.
- All eight active Chapter 3 graphic files are hash-identical to their pre-audit versions. Published scientific artwork was not redesigned.
- C2’s original vector drawing paths remain present. Only the tick-text display and its label backgrounds changed. The four C2 axes retain the same numeric tick values and centers.
- The final full build used pdflatex, BibTeX, and repeated passes. There are no errors, warnings, missing graphics, undefined references, or layout warnings. The 192 contents entries, 56 visible figure-list entries, and 20 visible table-list entries all link to their printed pages. Hidden subfigure list records are excluded because the class does not typeset them.

## Clean export format and preserved sources

The five complex crop assets are now lossless **600 dpi image-backed PDFs**, containing only the intended visible page. Their original vector/PDF sources are preserved under each chapter’s `Components/crop_cleanup` folder. The cleaned exports match the original visible output at that resolution; the original sources remain available for future vector editing. This prevents a converter from exposing discarded panels or article fragments by changing a crop or Form bound. It does not claim unlimited-resolution vector equivalence.

The full dissertation remains untagged, with the existing alt-text sidecars retained. This audit concerns cropping, placement, captions, panel labels, and rendering. It does not resolve the separate pending scientific/author decisions in UNRESOLVED_PROPOSED_CHANGES.md or independently re-verify every inherited measurement or citation.

## Reproduction and evidence

- `figure_audit/ACTIVE_FIGURE_SOURCE_AUDIT_BEFORE.json` and `ACTIVE_FIGURE_SOURCE_AUDIT.json`: original and final inventories/hashes.
- `figure_audit/ALL_PDF_CLIP_CONTENT_CHECK.json`: final deep inspection of every active PDF.
- `figure_audit/CROP_CLEANUP_MANIFEST.json`: five clean crops, pixel comparisons, and Figure 4.11 margin.
- `figure_audit/VISUAL_REPAIRS_MANIFEST.json`: exact C2 tick text changes and Figure 6.12 headings.
- `figure_audit/GRAPHICS_CONSERVATION_CHECK.json`: C2 plot paths and protected Chapter 3 graphics.
- `figure_audit/FINAL_FIGURE_AUDIT_CHECK.json`: delivered PDF hash, figure/page coverage, navigation, and output checks.
- `figure_audit/clean_cropped_assets.py` and `fix_final_figure_details.py`: repeatable postprocessing recipes. Regenerate from the preserved inputs; do not restore an old cropped wrapper over an active clean export.

**Working source:** `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Final\main.tex`. **Full output:** `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Notes\revision_20261123\WORKING_DISSERTATION.pdf`. **Report:** `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Notes\revision_20261123\FULL_FIGURE_AUDIT_REPORT.md`. No commit, push, submission, or Overleaf change was made.
**Stable download copy:** `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Notes\revision_20261123\WORKING_DISSERTATION_FIGURE_AUDIT.pdf` (same hash as the current working PDF). Figure 6.12’s unchanged native PNG is preserved at `D:\Github\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Figures\60-sns\Components\crop_cleanup\cad_supported.png` as a regeneration ingredient; the chapter root includes only its active PDF wrapper.
