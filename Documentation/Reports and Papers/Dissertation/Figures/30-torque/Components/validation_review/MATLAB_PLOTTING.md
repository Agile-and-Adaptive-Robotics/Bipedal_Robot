The active dissertation figures use the Codex layout and saved plotted arrays.

In MATLAB, set this folder as the current folder, then run:

```matlab
plot_extensor_validation
plot_flexor_validation
```

These write `extensor_validation.pdf` and `flexor_validation.pdf` at the chapter figure root. Native `.fig` and check JSON files stay in this Components folder. To inspect exports without replacing active figures:

```matlab
plot_validation("extensor", "D:/temp/validation_check")
plot_validation("flexor", "D:/temp/validation_check")
```

The renderer reads the saved 100-point model/reference arrays and the original 9/15 measurement arrays. It reads palette entries 5, 6, and 7 directly from `Code/Matlab/Colors.m`. Measurements below 600 kPa use magenta 2 (entry 6) and diamonds; other measurements use indigo circles. The legend states the actual 600 kPa classification threshold. No recorded pressures lie between 600 and 620 kPa in these datasets. The model curve remains at 620 kPa.

`draw_validation.py` is the vector renderer for the accepted Codex artwork. The MATLAB renderer uses the same axes limits, plotted arrays, fonts, legend contents, colors, and pressure groups; renderer-specific tick and glyph placement may differ. Neither renderer runs identification or route optimization. The older extensor and flexor publication scripts now call this MATLAB renderer for their final active dissertation exports; their historical paper exports remain separate.
