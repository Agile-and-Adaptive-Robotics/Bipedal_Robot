# Li mechanics and the revised bilateral controller

**The timing fit restored the Stage 1 period.** Changing two crossed synapses shortened the rhythm from 1.316 to 1.224 s. Setting the common rhythm generator (RG) sodium inactivation time constant to 210 ms brought it back to 1.3165 s. With spindle feedback in Stage 2, the period was 1.3155 s. The revised controller reduced the average response to one hip disturbance when feedback was enabled. The earlier controller still gave a slightly smaller response to the same disturbance.

These results apply to the 100-neuron nonspiking bilateral controller attached to the Li mechanical model. They compare the earlier [circuit](../variant/variant.py) with the [revised circuit](variant.py). The controller combines the bilateralrg2 template with added sensory, contact, and commissural pathways.

## How the signal crosses between legs

On each side the extensor commissural interneuron formerly inhibited the opposite extensor RG half-center. It now excites the opposite extensor RG interneuron, which inhibits the opposite flexor half-center. Both changes retained the maximum conductance of 0.080 µS. Moving the destination and changing the synaptic reversal potential together changes which half-center receives inhibition.

Midway through left extension in the retimed Stage 1 cycle, the left commissural interneuron supplied +0.479 nA to the right extensor interneuron. In the earlier circuit, it supplied −0.221 nA directly to the right extensor half-center at the corresponding phase. For a small sustained change in the left commissural voltage, the revised local voltage gains were +0.113 mV/mV at the right extensor interneuron and −0.201 mV/mV at the right flexor half-center. Both gains use the same input. The [bilateral measurements](crossed_transfer.csv) distinguish the immediate synaptic current from the effect transmitted through the circuit.

## Stage 1 timing and both handoffs

The [timing search](retime.py) tested one parameter shared by the four RG half-centers. The candidate time constants were 203, 207, 209, 210, 211, and 213 ms. The timing objective used a 1.315 s period, a 0.50 s interval between flexor and extensor onsets, and half a cycle between sides. All six timings used the revised circuit, the same tonic drive, and the same synaptic strengths. The file fit_air preserves the winning trial time3.

An onset is the first upward crossing of 2 mV by a nonspiking neuron's graded potential. The measurement starts after 2 s of settling. Each pair of successive flexor RG onsets defines one flexor interval. Extensor intervals are defined separately. Pattern formation (PF) and motor neuron (MN) onsets must fall in the corresponding interval on that side. The [event table](onsets.csv) counts missing and extra events. Means below give **left / right** delays in milliseconds from the corresponding RG onset. The Stage 1 hip and knee PF delays coincide, as do the hip, knee, and ankle MN delays.

| Stage 1 circuit | Flexor RG period (s) | PF after flexor onset (ms) | MN after flexor onset (ms) | PF after extensor onset (ms) | MN after extensor onset (ms) |
|---|---:|---:|---:|---:|---:|
| Earlier, 187 ms | 1.3160 | 234 / 234 | 362 / 362 | 228 / 228 | 354 / 354 |
| Revised, 187 ms | 1.2240 | 236 / 236 | 362 / 362 | 216.5 / 217 | 344 / 344 |
| Revised, 210 ms | 1.3165 | 235 / 234.5 | 361.5 / 361.5 | 224 / 224 | 350 / 350 |

The 2 ms sampling interval applies to individual events. Averaging over cycles produces fractional milliseconds. In the retimed Stage 2 trial, spindle feedback shortened the mean hip flexor MN delay from 361.5 to 330.5 ms on both sides. The hip extensor MN delay fell from 350 to 332.5 ms on the left and 332.7 ms on the right.

[Timing comparison, PDF](timing_compare.pdf) · [Bilateral traces, PDF](timing.pdf) · [All onset statistics](timing.csv)

![Comparison of timing across the change in crossed connections and the timing fit](timing_compare.png)

![Bilateral rhythm generator, pattern formation, and motor neuron voltages at the two handoffs](timing.png)

## Stage 2 validation with a right hip torque

A 60 ms extension torque of −7.95966 N·m was applied at the right hip in suspension. For each condition the corresponding unperturbed trajectory was subtracted sample by sample. The root mean square (RMS) of the right hip, knee, and ankle angle deviations covers 657 samples over 1.314 s from torque onset. Each pair below lists **Ia and II feedback off / on**. Ground contacts and muscle Ib feedback were inactive.

| Circuit and pulse timing | Time after hip flexor MN onset (ms) | Three-joint RMS (°) | Peak absolute hip deviation (°) |
|---|---:|---:|---:|
| Earlier, 187 ms | 60 / 60 | 0.2442 / 0.2342 | 1.049 / 1.065 |
| Revised, 187 ms, earlier clock times | 276 / 282 | 0.7507 / 0.7693 | 1.955 / 1.975 |
| Revised, 187 ms, aligned to MN onset | 60 / 60 | 0.2994 / 0.2562 | 0.935 / 0.989 |
| Revised, 210 ms, aligned to MN onset | 60 / 60 | 0.2772 / 0.2452 | 1.075 / 1.075 |

The earlier clock times moved the disturbance more than 200 ms later in the motor burst. Matching the delay after MN onset reversed the apparent effect of feedback at 187 ms. At that delay, feedback reduced RMS by 14.4% with the 187 ms gate and by 11.5% with the 210 ms gate. Peak hip deviation increased at 187 ms and changed by less than 0.00001° at 210 ms. These single-pulse measurements show why both the phase and the response metric matter. They do not establish improved disturbance rejection throughout a stride.

[Pulse times, trial names, and per-joint RMS](torque_validation.csv) · [Response figure, PDF](response.pdf)

![Right-leg joint responses relative to their unperturbed controls](response.png)

## Four-phase functional subnetwork analysis

The local analysis uses the recorded voltage of every neuron and the recorded values of the four slow sodium inactivation gates. The 104 state variables describe each snapshot. For each side, the final complete cycle after settling with one extensor onset was sampled at the flexor onset, the midpoint of flexion, the extensor onset, and the midpoint of extension. The [state table](phase_states.csv) lists the snapshot times. Each transfer calculation holds external currents fixed and imposes a small voltage change at the source.

For perturbations about the snapshot, let $D$ contain membrane capacitances and gate time constants, and let $K$ be the negative derivative of the current and gate balances with respect to the states. With $s$ the complex Laplace variable, write $A(s)=sD+K$. Let $u$ denote the imposed voltage and $y$ the measured voltage. The index set $m$ contains the remaining states. Eliminating $m$ gives

$$
H(s)=\frac{\delta y}{\delta u}
=-\frac{A_{yu}-A_{ym}A_{mm}^{-1}A_{mu}}
        {A_{yy}-A_{ym}A_{mm}^{-1}A_{my}}.
$$

The software eliminates the active intermediate states and checks the result against a direct solve of the full linearized network with the same input clamp. At precisely 0 or 5 mV, where the activation slope changes abruptly, both checks use zero slope. During a burst a saturated synapse can carry current while its incremental gain is zero.

For example, at 6.256 s during left flexion in fit_air, the hip flexor PF voltage drives the hip flexor MN. The MN excites its Renshaw interneuron, which inhibits the MN. Let $G_i$ be total incremental conductance, $C_i$ membrane capacitance, and $J_{ij}$ the input current slope at cell $i$ with respect to cell $j$'s voltage. Using $P,M,R$ for PF, MN, and Renshaw, respectively, the two equations are

$$
(C_Ms+G_M)\delta V_M=J_{MP}\delta V_P+J_{MR}\delta V_R,\qquad
(C_Rs+G_R)\delta V_R=J_{RM}\delta V_M.
$$

With time in seconds and conductance in µS, substituting the second equation into the first yields

$$
\frac{\delta V_M}{\delta V_P}=
\frac{J_{MP}(C_Rs+G_R)}{(C_Ms+G_M)(C_Rs+G_R)-J_{MR}J_{RM}}
=\frac{0.902721(0.03s+1.252621)}
{(0.03s+1.461356)(0.03s+1.252621)+0.626311(1.361354)}.
$$

The [stored coefficients](hip_example.json) give a DC gain of 0.421432 mV/mV and a magnitude of 0.422962 mV/mV at the cycle frequency. The sampled model gives 0.423027 mV/mV at the same frequency.

The 2 ms implementation updates the inactivation gate before evaluating sodium current. The sampled calculation differentiates through this update and uses $(\exp(i\omega\Delta t)-1)/\Delta t$ in place of $s$ for angular frequency $\omega$ and step $\Delta t$. The [analysis script](phase.py) also differentiates the compiled current equations independently by complex-step differentiation. Across [13 conditions](fsa_trials.json) the largest absolute difference in Jacobian entries was $1.43\times10^{-14}$ or less.

| Local transfer tests | Tests | Nonzero magnitude at cycle frequency | Maximum continuous error | Maximum sampled error |
|---|---:|---:|---:|---:|
| [RG or PF to same-side MN](transfer.csv) | 624 | 102 | 2.26 × 10⁻¹⁶ | 3.94 × 10⁻¹⁶ |
| [Extensor commissural neuron to opposite RG cells](crossed_transfer.csv) | 312 | 138 | 1.19 × 10⁻¹⁶ | 9.31 × 10⁻¹⁷ |

Errors are upper bounds in mV/mV over DC, the recorded cycle frequency, and twice that frequency. Of these tests, 432 motor and 216 commissural tests used the revised controller. The remaining tests used the earlier circuit. The local voltage reductions agree with their full linearizations. Mechanical stability and recovery require separate time-domain measurements. The local torque estimate in the motor table holds muscle length and moment arm fixed.

## Joint periods on the ground

For each joint the [joint analysis](joint_periods.csv) reports the angle range and the lag with maximum correlation over 0.80–1.80 s after settling. These periods measure repeated motion. Foot contact and forward displacement require separate measurements. Values are **left / right** in seconds for the revised 210 ms controller.

| Trial | Hip | Knee | Ankle |
|---|---:|---:|---:|
| fit_full | 1.314 / 1.308 | 1.316 / 1.318 | 1.322 / 1.314 |
| fit_zero | 1.316 / 1.316 | 1.316 / 1.318 | 1.318 / 1.316 |
| fit_quarter | 1.314 / 1.314 | 1.314 / 1.314 | 1.316 / 1.314 |

## Stage 5 after the conductance search

**The two 30 s trials preserved left–right alternation in the RG and PF layers. Both missed the original motor timing criterion.** The [planar trial](runs/long_plane_thresh_3_08.json) and [compliant lateral guide trial](runs/long_free_thresh_3_08.json) used the same final conductances. These are separate ground settings from the timing fit above.

For every interval from one left onset to the next, the right onset delay was divided by that interval and multiplied by 360°. Each interval contained exactly one corresponding right onset. The hip PF and the shared knee and ankle PF gave the same periods and phases to the precision shown. Periods give left / right values.

| Trial | Layer | Flexor period (s) | Right flexor phase | Extensor period (s) | Right extensor phase |
|---|---|---:|---:|---:|---:|
| Planar | RG | 1.3158 / 1.3159 | 179.95° | 1.3160 / 1.3160 | 180.05° |
| Planar | PF | 1.3157 / 1.3157 | 178.84° | 1.3160 / 1.3158 | 180.05° |
| Compliant guide | RG | 1.3148 / 1.3147 | 179.88° | 1.3146 / 1.3147 | 180.14° |
| Compliant guide | PF | 1.3148 / 1.3146 | 179.80° | 1.3147 / 1.3147 | 180.18° |

The [joint periods](additional_joint_periods.csv) ranged from 1.314 to 1.316 s. The largest left–right difference in [neural phase](final_phase.csv) from the half-cycle target was 1.16°. The 2 mV criterion is a measurement convention. Below 2 mV a graded potential can still change muscle force.

### Which motor neurons missed the criterion?

All six flexors and both knee extensors crossed 2 mV exactly once in each corresponding complete interval in both trials. The hip and ankle extensors showed the following exceptions. Counts give complete intervals with one upward crossing divided by all complete intervals. The single left ankle extensor crossing recorded after 2 s with the guide lay outside those complete intervals.

| Extensor MN | Planar crossings | Guide crossings | Planar mean peak (mV) | Guide mean peak (mV) |
|---|---:|---:|---:|---:|
| Left hip | 0/20 | 0/20 | 1.856 | 1.856 |
| Right hip | 19/20 | 17/20 | 2.006 | 2.004 |
| Left ankle | 0/20 | 0/20 | 1.878 | 1.866 |
| Right ankle | 19/20 | 0/20 | 2.103 | 1.957 |

### Supplemental motor timing

The following delays locate the maximum MN potential in each interval between successive RG onsets of the same action. A peak can occur after the next handoff. These averages describe the timing of the graded potential even when it stays below 2 mV. Choosing one maximum per interval cannot independently establish that the MN produced one burst per cycle. Broad peaks also make the exact time sensitive to small variations. For example, the planar left hip flexor peak had a standard deviation of 48 ms.

| Motor neuron | Planar peak delay L / R (ms) | Guide peak delay L / R (ms) |
|---|---:|---:|
| Hip flexor | 438 / 526 | 429 / 526 |
| Knee flexor | 415 / 412 | 416 / 416 |
| Ankle flexor | 416 / 413 | 417 / 417 |
| Hip extensor | 547 / 554 | 579 / 572 |
| Knee extensor | 734 / 826 | 776 / 739 |
| Ankle extensor | 821 / 827 | 765 / 821 |

[Original onset measurements](additional_timing.csv) · [Complete intervals](additional_onsets.csv) · [Motor summary](final_motor.csv) · [Every maximum](final_motor_maxima.csv)

![Planar configuration showing bilateral RG, PF, and motor potentials with the original event criterion](final_plane.png)

[Planar timing, PDF](final_plane.pdf) · [Compliant guide timing, PDF](final_guide.pdf) · [Compliant guide timing, PNG](final_guide.png)

The same four-phase analysis was repeated on both [final sets of recorded states](additional_phase_states.csv). The [96 motor transfers](additional_transfer.csv) and [48 commissural transfers](additional_crossed_transfer.csv) agreed with the full linearized systems within 2.33 × 10⁻¹⁶ mV/mV. See the [additional validation log](additional.log) for the independent Jacobian checks.

## Reproduction from saved traces

From this directory, run the following PowerShell commands. The scripts read [revised trials](runs/) and [earlier trials](../variant/runs/). They regenerate the tables and figures from the saved data without running the mechanical simulation.

~~~powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
& D:\Anaconda\envs\myo\python.exe -B phase.py
& D:\Anaconda\envs\myo\python.exe -B figures_neural.py
& D:\Anaconda\envs\myo\python.exe -B phase.py --addendum long_plane_thresh_3_08 long_free_thresh_3_08
& D:\Anaconda\envs\myo\python.exe -B final_neural.py
~~~

[Analysis log](fsa.log) · [Stage 1 and 2 figure source](figures_neural.py) · [Stage 5 timing and figure source](final_neural.py)
