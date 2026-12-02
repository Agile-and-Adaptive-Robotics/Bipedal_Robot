# Figures 4.13 and 4.14: approved Codex rendering and pressure styling

Ben selected the Codex figures. The active PDFs use that layout, with “Predicted, 620 kPa” for the magenta curve. Colors.m entry 6, magenta 2 (#9D02D7), identifies measured points below 600 kPa. Diamonds distinguish this group from indigo circles in grayscale. All nine extensor points and ten of fifteen flexor points belong to this group; the other five flexor points are above 620 kPa. There are no pressures in the 600–620 kPa interval, so those thresholds happen to select the same points here. The legend states the implemented threshold: “Measured, below 600 kPa.”

All measurement coordinates, pressures, marker opacity, and both 100-point curves are retained. Captions and alt text describe the current marker groups. No pressure-specific prediction markers were restored.

MATLAB plotters: Figures/30-torque/Components/validation_review/plot_extensor_validation.m and plot_flexor_validation.m call plot_validation.m. Both were tested through the shared function in MATLAB R2025a using a temporary export directory. Assertions verified the plotted arrays, counts, group masks, palette colors, and legend text. Saved check JSONs are alongside this note. MATLAB_PLOTTING.md gives regeneration commands. The older extensor and flexor publication scripts now call this renderer for the active dissertation outputs. Their historical paper exports remain separate. Renderer-specific tick/glyph placement may differ; the accepted active PDFs remain the Codex vector rendering.

The full dissertation rebuilt successfully: 356 pages, zero errors, undefined references, missing figures, or warnings. Updated figure pages are PDF leaves 137 and 138. PDF: D:\temp\dissertation_revision_20261122\build_review\main.pdf. SHA-256: 687df0d0e612198e6a24063ca5f4245d78faa7c68dbb2cad2f0491152b8471f0.

This approval resolves figure-version selection and the requested legend/color changes only. Other proposed reconciliation changes and glossary inclusion remain pending. The earlier comparison companion preserves the alternatives before this styling change and is not the current figure proof.
