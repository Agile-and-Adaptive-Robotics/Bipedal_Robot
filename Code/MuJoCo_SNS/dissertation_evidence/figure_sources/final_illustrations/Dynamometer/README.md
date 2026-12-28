# Knee dynamometer for Chapter 7

Use [the PDF](knee_dynamometer.pdf) at the full 6.39-inch manuscript width. [Figure source](figure.tex) replaces the existing figure environment in §7.2.2.1 and retains its label. A height cap would reduce the type. The [preview](knee_dynamometer.png) and [alternative text](knee_dynamometer_alt.txt) accompany the PDF.

## Apparatus and signs

- **A.** The [seated illustration](seated_reference.png) comes from the previous local draft. The original was generated from the [illustration brief](file:///C:/Users/Ben%20Bolen/Dissertation_Handoff/Advisor_Scoring/Dec15_Revision/Research/Figure_sources/knee_prompt.txt). The leaders identify the motor drive, shaft angle encoder, lever, and cuff in a generic human test. The motor and shaft locations are schematic. The published device used a geared motor and chain drive.
- **B.** The proposed robot test fixes the thigh and couples the shank to the lever. The flexor and extensor BPAs actuate the robot. The diagram shows one posture, schematic tendon routes, and the instantaneous knee axis. The coupling has to accommodate the moving center of the four-bar mechanism. With extension counterclockwise in this view, the dynamometer exerts a downward and leftward reaction force on the shank during a resisted extension. Its clockwise moment is the reaction torque. The torque arrow represents the effect of the same force about the axis. Count the load once.
- **C.** The encoder gives angle, and angular velocity follows by differentiation. The load cell and motor current serve as cross-calibration references for the torque sensor. Mechanical power requires the knee torque and knee angular velocity in the same coordinate and sign convention. The measured reaction moment has the opposite sign to the moment delivered to the load. Dynamic estimation of actuator torque would also require gravity, inertia, friction, transmission geometry, and fixture effects. Positive knee power indicates delivery and negative power indicates absorption.
- **D.** This graph shows human measurements during assisted knee extension. Aksöz et al. used electrical stimulation of the right quadriceps over 6 min (100 µs, 40 mA, 35 Hz). The graph preserves the authors’ extension angle convention with 180° at full extension. Their study reports 22 W mean power and 47 W peak power. These human measurements cannot quantify the proposed robot's performance. The original inset in slide 74 is small. The larger power-versus-angle plot in the same article has defined units, a readable horizontal scale, and reported numerical landmarks.

## Source and reproducibility

Aksöz et al. (2019), [Design of an isokinetic knee dynamometer for evaluation of functional electrical stimulation strategies](https://doi.org/10.1016/j.medengphy.2019.07.010), *Medical Engineering & Physics* 73, 100–106. See the [local Zotero attachment](file:///D:/Zotero/storage/KGMQFGWK/) and bibliography key `aksoz_design_2019`. Figure 3 gives the instrumentation, Section 3 reports the summary powers, and Figure 6 on p. 105 gives the response curve. [Defense slide 74](file:///D:/temp/Dec15_advisor/slide74_image71.png) contains their Figure 3.

[Digitization script](digitize_power.py) reads the published mean curve and estimates its center at each abscissa from the graph ticks. The [86 digitized samples](human_extension.csv) retain one decimal place to regenerate the plot. They are approximate graphical readings. The [unrounded maximum](digitization.txt) is 46.51 W near 108°, consistent with the published peak after rounding. The 22 W reference line uses the reported mean. It is independent of averaging the digitized samples by angle.

From this directory on easteregg2, rebuild the figure with the following commands. The first command is optional because the digitized data are included.

```powershell
$py = 'D:\Anaconda\envs\myo\python.exe'
& $py .\digitize_power.py
& $py .\draw_dynamometer.py
& $py .\verify.py
pdftoppm -singlefile -r 180 -png knee_dynamometer.pdf knee_dynamometer
```

[Verification](verification.txt) covers embedded fonts, text bounds, the signs of the reaction load and torque, and the numerical source. The main diagram, leaders, lettering, and plotting geometry are vector objects. The seated human illustration is embedded at native resolution.
