# Li walker support and contact audit

These results use recorded positions and forces only. The analysis starts at 2 s to separate initial settling. Each row refers to a completed trace. Completion alone establishes no walking result. The **prior** rows use the earlier 100-cell controller. **Soft rail** denotes lateral, roll, and yaw springs and damping. **Exact plane** denotes the constrained three-coordinate trunk. Separate vertical and pitch assistance appears in the force audit. Zero vertical bias can still leave a spring lifting the trunk.

| Trial | Constraint | Count L/R | Mean stride period L/R, s | Peak clearance L/R, mm | Slip L/R, mm | Single / double / neither, % | Mean lift, % | Pitch range, ° | Trunk height, m | Peak 20 ms impulse, N·s | Travel, m |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| prior_full | soft_rail | 8/8 | 1.312/1.309 | 22.1/32.8 | 52.6/34.5 | 95.9/4.1/0.0 | 61.4 | -2.6 to 3.2 | 0.971 to 0.982 | 6.55 | 5.748 |
| prior_zero_bias | soft_rail | 8/8 | 1.316/1.307 | 19.9/20.3 | 56.0/51.8 | 86.3/13.7/0.0 | 31.7 | -1.0 to 1.9 | 0.957 to 0.979 | 10.81 | 5.164 |
| same_full | soft_rail | 8/9 | 1.213/1.206 | 28.7/35.6 | 23.0/24.9 | 93.2/2.4/4.4 | 61.2 | -2.7 to 2.2 | 0.965 to 0.981 | 8.07 | 7.702 |
| same_zero_bias | soft_rail | 8/9 | 1.221/1.219 | 30.6/34.6 | 9.8/16.5 | 90.6/9.4/0.0 | 18.8 | -2.3 to -0.3 | 0.959 to 0.978 | 13.43 | 6.828 |
| fit_full | soft_rail | 7/8 | 1.312/1.310 | 22.4/32.6 | 52.2/35.9 | 96.4/3.6/0.1 | 61.4 | -2.4 to 3.1 | 0.971 to 0.982 | 7.24 | 5.656 |
| fit_zero | soft_rail | 8/8 | 1.317/1.309 | 19.5/20.6 | 53.9/53.1 | 86.1/13.9/0.0 | 32.3 | -1.3 to 1.5 | 0.957 to 0.979 | 10.72 | 5.033 |
| fit_quarter | soft_rail | 7/8 | 1.300/1.303 | 41.7/46.2 | 11.1/13.6 | 85.8/14.2/0.0 | 3.9 | -8.4 to 0.7 | 0.966 to 0.977 | 13.63 | 4.934 |
| fit_half | soft_rail | 17/18 | 0.564/0.528 | 3.4/4.6 | 92.4/76.5 | 59.1/40.9/0.0 | 55.1 | -3.0 to 10.6 | 0.921 to 0.979 | 11.15 | 3.708 |
| fit_lift | soft_rail | 7/10 | 1.314/1.020 | 84.1/66.4 | 14.5/11.6 | 95.3/0.0/4.7 | 83.3 | -24.2 to -17.3 | 0.945 to 0.955 | 4.69 | -0.110 |
| thresh_3_08 | exact_plane | 7/8 | 1.306/1.308 | 26.5/29.2 | 10.8/12.6 | 86.5/13.5/0.0 | 0.0 | -2.3 to 12.8 | 0.964 to 0.978 | 15.86 | 5.144 |
| long_plane_thresh_3_08 | exact_plane | 21/22 | 1.313/1.313 | 27.8/30.9 | 10.2/11.8 | 87.3/12.7/0.0 | 0.0 | -2.3 to 12.8 | 0.964 to 0.979 | 16.15 | 15.681 |
| long_free_thresh_3_08 | soft_rail | 21/22 | 1.314/1.318 | 28.3/26.9 | 13.0/12.6 | 84.6/15.4/0.0 | 0.0 | -3.5 to 12.8 | 0.968 to 0.978 | 12.35 | 13.806 |

## Landing and foot geometry

First load is measured from the start. All remaining entries refer to the scored interval. A force-free gap requires both feet below 0.000001 N in the raw data. A clean air gap also requires the entire geometry of both feet above the ground. Penetration is the largest depth of any sole, toe, or contact-pad corner below the modeled surface. It quantifies overlap in the compliant contact calculation. It remains a limitation of these trials. The lowest peak clearance is the smallest maximum clearance across that side's complete strides.

| Trial | First load L/R, ms | Complete strides L/R | Lowest peak clearance L/R, mm | Largest sole penetration L/R, mm | Force-free gaps | Clean air gaps | Longest clean air gap, ms | Peak summed force, N | Speed, m/s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| prior_full | 20/36 | 7/7 | 20.5/26.6 | 11.72/11.64 | 14 | 14 | 6 | 1394.4 | 0.575 |
| prior_zero_bias | 14/26 | 7/7 | 19.2/16.5 | 9.66/8.85 | 0 | 0 | 0 | 3117.6 | 0.516 |
| same_full | 20/36 | 7/8 | 22.4/30.1 | 12.79/12.89 | 22 | 22 | 56 | 474.3 | 0.770 |
| same_zero_bias | 14/26 | 7/8 | 30.4/33.6 | 7.85/7.40 | 0 | 0 | 0 | 769.5 | 0.683 |
| fit_full | 20/36 | 6/7 | 20.8/26.1 | 11.53/11.48 | 13 | 13 | 4 | 1657.6 | 0.566 |
| fit_zero | 14/26 | 7/7 | 18.6/16.5 | 9.00/9.25 | 0 | 0 | 0 | 3075.5 | 0.503 |
| fit_quarter | 14/24 | 6/7 | 40.7/45.3 | 7.92/7.68 | 0 | 0 | 0 | 764.2 | 0.493 |
| fit_half | 14/24 | 16/17 | 0.8/1.0 | 16.35/15.80 | 10 | 10 | 14 | 2543.2 | 0.371 |
| fit_lift | 14/26 | 6/9 | 83.7/-0.3 | 2.93/2.99 | 7 | 7 | 20 | 290.7 | -0.011 |
| thresh_3_08 | 14/24 | 6/7 | 22.7/24.1 | 7.99/8.08 | 0 | 0 | 0 | 886.3 | 0.514 |
| long_plane_thresh_3_08 | 14/24 | 20/21 | 22.7/24.1 | 8.00/8.09 | 0 | 0 | 0 | 908.7 | 0.560 |
| long_free_thresh_3_08 | 14/24 | 20/21 | 26.4/24.4 | 8.37/7.32 | 0 | 0 | 0 | 707.1 | 0.493 |

The two long comparisons both retained an out-of-plane constraint. The exact plane permits fore-aft translation, vertical translation, and pitch while the rail uses corrective lateral force and roll and yaw moments. Zero recorded applied force in the planar case does not include reaction forces implied by its suppressed coordinates. The name “long_free” identifies the soft-rail run. Neither trial tests unconstrained balance in three dimensions.

## How to read the measurements

- **Counts and timing.** A foot carries load when its summed normal force exceeds 5% of body weight after a centered 51-sample median filter on that binary test. Counts use rising transitions inside the analysis window. These are loading events. Consecutive onsets on the same foot give the stride period. The first partial stance and last partial stride are excluded from complete-stride means. Each side is reported separately. Single, double, and neither refer to exactly one, two, or zero loaded feet. Brief unfiltered gaps are reported separately in the CSV.
- **Contact and altitude.** [All cases](support_cases.csv) lists initial contact above 0.000001 N, first unfiltered 5% loading, initial and final trunk heights, and full-trial peak forces and moments. [Landings](landings.csv) lists each scored onset, preceding unloaded interval, subsequent complete stance, and trunk pose. Height is the root origin above the ground. Positive pitch denotes forward lean. Travel uses the change in root position during the analysis window.
- **Clearance and slip.** [Stride data](stride.csv) use the lowest corner across the foot, toe, and both contact pads. Each summary clearance is the mean of the stride peaks on that side. Estimated fore-aft slip follows the same near-ground local corners one step forward, averaging the motion of corners within 0.1 mm of the lowest one. The table gives mean accumulated absolute fore-aft displacement during loading above 5% of weight before filtering. This is a geometric proxy sensitive to rotation, contact deformation, and sampling. Signed displacement and horizontal path length are separate columns. The inherited field step_to_same_foot_m is the heel-pad center's stride displacement.
- **Impulse.** Peak 20 ms impulse is the greatest sliding sum of the two feet's normal forces over ten 2 ms samples, multiplied by 0.002 s. It includes body weight. Per-foot peak values, full-stance impulses, initial contact impulses, and peak force are separate. The 20 ms window is a reporting choice. The guide is excluded from ground impulse.
- **Verification.** [Ground audit](ground_audit.csv) includes the discrepancy between reconstructed pad heights and recorded heights, checked below 0.00000001 m. Ground geometry is identical between versions. The reconstruction uses the saved world pose for either root implementation. Failed or nonfinite trials are retained in the case ledger and excluded from the completed-trace table. No time stepping or controller simulation is performed.

[Analysis script](support.py) reads the saved runs. Pass additional trial names on its command line to include them with the default comparisons.
