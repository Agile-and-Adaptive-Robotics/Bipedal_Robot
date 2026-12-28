# Restoring the OpenSim views in Figures 6.2 and 6.7

The original [full manuscript](file:///C:/Users/Ben%20Bolen/Dissertation_Handoff/Advisor_Scoring/Dec15_Revision/Bolen-Dissertation.pdf) omits the left OpenSim view in Poppler on printed pages 138 and 153 (PDF pages 158 and 173). MuPDF renders both original panels. Both figure PDFs store the transparency mask of the OpenSim view as ICC-based grayscale. Poppler reports “Bad image parameters” and skips those views. These were the only two soft masks in the full proof with that declaration.

Changing the color space of each soft mask to DeviceGray restores the missing views. This change preserves every original image sample, placement, panel heading, and diagram element. [Verification](verification.txt) compares every PDF object and raw stream, checks both renderers at 144 dpi, and tests the unaffected regions pixel for pixel. The [original composition script](file:///D:/GitHub/Bipedal_Robot/Documentation/Reports%20and%20Papers/Dissertation/Figures/60-sns/Components/model_comparisons/recompose_models.py) places the OpenSim captures with their original masks. Reapply the repair to the generated figures if the original script is used again.

| Figure | Replacement | Poppler comparison | Alternative text |
|---|---|---|---|
| 6.2 | [Human model](figs/60-sns/gait2392_human_models.pdf) | [Before](verification/gait2392_human_models_before.png) · [After](verification/gait2392_human_models_after.png) | [Description](figs/60-sns/gait2392_human_models_alt.txt) |
| 6.7 | [Robot model and interface](figs/60-sns/gait2392_robot_models.pdf) | [Before](verification/gait2392_robot_models_before.png) · [After](verification/gait2392_robot_models_after.png) | [Description](figs/60-sns/gait2392_robot_models_alt.txt) |

Copy the two PDFs to the working draft's `figs/60-sns` folder. They retain both filenames and dimensions, so lines 75 and 205 of `chapters/60-sns.tex` require no changes. Figure 6.7D is already a separate file. Leave it in place. The alternative text accompanies the graphics for accessibility.

## Recreate and test

From this folder on easteregg2, run the [repair script](repair_pdf_mask.py) against the original December 15 upload. It requires NumPy, PyMuPDF, and Poppler's pdftoppm on the path. The default output is this folder. To use a different source, set `--source` to a directory containing the two original figure PDFs. Use `--out` to choose a separate output folder.

~~~powershell
& 'D:/Anaconda/envs/myo/python.exe' './repair_pdf_mask.py'
~~~

The local originals and live review project remain untouched.

