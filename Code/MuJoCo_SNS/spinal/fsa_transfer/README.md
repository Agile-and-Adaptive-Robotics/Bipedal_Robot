# Named neural transfer functions

This solver takes two neuron names and eliminates all other unknowns from the **local** equations of a deterministic nonspiking network. The output is a change in membrane potential. The input is either an imposed membrane potential or a current delivered to one cell. The source controller remains unchanged.

## Run a W2L calculation

From PowerShell on easteregg2, use a different output directory for each experiment.

```powershell
Set-Location D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal
$py = 'D:\Anaconda\envs\myo\python.exe'
& $py -m fsa_transfer W2L --list
& $py -m fsa_transfer W2L --input 'R RG flx' --output 'R Knee MN flx' --drive voltage --out D:\temp\w2l_voltage
& $py -m fsa_transfer W2L --input 'R RG flx' --output 'R Knee MN flx' --drive current --out D:\temp\w2l_current
& $py -m fsa_transfer fsa_transfer/example.json --input RG --output MN --out D:\temp\small_example
& $py -m unittest -v fsa_transfer.test_transfer
```

Use --point with a JSON file such as {"R RG flx": -55.4, "R Knee MN flx": -61.1} to override any subset of the operating voltages in mV. Names must match exactly. Resolve duplicate names by using the unique IDs shown by --list. A voltage exactly on a synaptic threshold or saturation has two one-sided slopes. Select a point to either side and compare them.

To repeat the full nonlinear check, use the following command. The optional --fitted argument adds a separate connectivity and transfer check for the fitted 20-muscle archive. The nonlinear comparison uses the native 12-muscle network.

```powershell
& $py -m fsa_transfer.w2l_check --out D:\temp\w2l_verify --fitted D:\temp\W2L_Deng_comparison_20261210\Li_Deng_biarticular\cold_solve_handoffs\W2L_fitted_controller.npz
```

## Run the four Gait2392 families

Use a separate CLI process for each family. The builders share mutable parameters. The command loads the actuator names from the 92-muscle Gait2392 human model and constructs the nonspiking network. It runs a frequency-domain check with external inputs held constant. It does not advance a body or start optimization.

```powershell
Set-Location D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal
$py = 'D:\Anaconda\envs\myo\python.exe'
$env:MKL_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
& $py -m fsa_transfer W2Lvar --list
foreach ($family in 'W2Lvar','s3k','syn6','BiW2Lvar+') {
    & $py -m fsa_transfer $family --input RG_F_r --output MN_vas_med_r --out "D:\temp\fsa_examples\$family"
}
& $py -m fsa_transfer 'BiW2Lvar+' --four-cell --input RG_F_r --output MN_vas_med_r --out D:\temp\fsa_examples\fourcell
```

RG_F_r is the right flexor rhythm generator. MN_vas_med_r is the right vastus medialis motor neuron, a knee extensor. Use --list on the chosen family to find its own PF names. Use --drive current to inject a current instead of imposing the RG voltage. The stimulus units are nA and mV, respectively. For large circuits the complete symbolic result is the ordered list of scalar equations in symbolic.txt. Avoid expanding the repeated terms by hand.

| Selector | Source of the conductances |
|---|---|
| W2Lvar, s3k, syn6 | Standard builders with both legs and their default settings. These are independent of later gait-study checkpoints. |
| BiW2Lvar+ | The base [BiW2Lvar+ builder](../hunt_training/controller.py) with its runs/fitted weights, expression gate 1, and geometry factors held at 1. |
| BiW2Lvar+ --four-cell | The same builder with the separate [trained four-cell settings](../hunt_training/runs/fourcell_hunt_20261029_v1/TRAINING_COMPLETE.json) and corresponding weights. Includes the two inhibitory relays per leg for the rectus femoris and hamstrings. |

Each directory includes builder.json. It records the actual model, settings, and number of tiny negative fitted conductances rounded to zero on the analysis copy. Only negative values within one double-precision machine epsilon of zero are treated as roundoff. Synapse counts here include nonzero compiled conductances. The later [combined trunk and leg experiments](../reports_20261211/REPORT.md) add time-dependent gains and posture logic outside these builders.

**Interpretation.** The default family check uses the source voltage coordinates and a common, artificial 2.375 mV equilibrium within the 0–5 mV window. Each membrane has its own holding current. This point has unstable modes in all five examples above. Use it to check algebra, not to predict a settled response or stride timing. Use --point for a justified operating voltage at each cell. The optional --profile fsa20 is a separate redesign. Even with matching voltages, a cycle has evolving gate states and generally cannot be replaced by one equilibrium.

**Spiking.** The symbolic solver supports nonspiking cells. The [separate simulation runner](../spiking_comparison/run_trial.py) uses the positional modes graded and spiking for its specific rhythm, suspended, and ground cases. It has no general family selector. The [wrapper check](../spiking_comparison/check_wrapper.py) tests installation, spike output, and state restoration for s3k, w2lvar, syn6, and hunt (the base BiW2Lvar+). That is a construction test. It does not establish gait agreement or produce a spiking transfer function.

## Other networks

* **W2L** resolves to the 108-neuron virtual walker standalone file. Supply another compatible .asim directly for the same nonspiking IntegrateFireSim convention. Each enabled chemical connection must be instantaneous. The solver represents the source calcium activation and inactivation equations. It excludes the mechanical system, external stimulus schedule, and time-varying sensory input.
* **.npz** reads the neuron_names, neuron_ids, neuron_parameters, synapses, tonic_nA, and motor_source arrays in the fitted W2L export format. See [network.py](network.py) for the array order.
* **.json** follows [example.json](example.json). Each neuron needs a name, leak_uS, and C_nF. Optional fields are id, rest_mV, bias_nA, point_mV, and channels. Each synapse needs from and to IDs, g_uS, and E_mV. The default threshold low_mV is presynaptic rest and high_mV is 20 mV above it. Use absolute reversal potentials. A layout without cell and synapse parameters is insufficient.
* **SNS-Toolbox** accepts the standard nonspiking NumPy implementation and the repository's fixed inactivation time constant implementation. Pass the compiled backend and a list of names in compiled order, or pass the spinal model with its idx mapping. Specify time_unit="ms" when capacitances are in nF, or "s" when in µF. Distributed drives and sensory policies outside the compiled circuit are excluded. Spikes, explicit delays, electrical synapses, and arbitrary custom neuron equations require different model adapters.

```python
import numpy as np
from fsa_transfer import load_network, from_sns, save

net = load_network("W2L")
# Alternatively, with a compiled spinal controller already in memory
# net = from_sns(spinal_model, time_unit="s", point_mV=2.375)
lin = net.linearize({"R RG flx": -55.25})
h = lin.transfer("R RG flx", "R Knee MN flx", drive="voltage")
print(h.evaluate(2j*np.pi))  # 1 Hz
print(h.full(2j*np.pi))      # direct solution retaining every state
print(h.symbolic())          # SymPy expression in local coefficients
print(h.rational())          # polynomial ratio with numerical coefficients
save(h, "transfer_result", "W2L")
```

For a large recurrent network, use h.definitions and h.result to keep repeated subexpressions compact. Fully expanding a large network may exhaust memory. The CLI automatically exports a single expression for small equations and a polynomial ratio for up to 100 relevant states. Override the latter with --polynomial or --no-polynomial. Use h.evaluate for numerical work. High-order polynomial coefficients can span hundreds of orders of magnitude.

## What is eliminated

Let $v_i$ denote membrane potential in mV. At an operating voltage $v_i^*$, the fraction of presynaptic activation from neuron $i$ to neuron $j$ is

$$
a_{ji}=\min\left(1,\max\left(0,\frac{v_i^*-E_{\rm lo}}{E_{\rm hi}-E_{\rm lo}}\right)\right).
$$

The current into $j$ is $\bar g_{ji}a_{ji}(E_{ji}-v_j)$. Its two derivatives contribute the signed forward gain $J_{ji}=\bar g_{ji}a'_{ji}(E_{ji}-v_j^*)$ and the local conductance $\bar g_{ji}a_{ji}$, respectively. A saturated input can still load the receiving membrane even though its forward gain is zero. For an ionic gate $y$, the steady fraction is $[1+k\exp(b(v_{1/2}-v))]^{-1}$. The JSON gate fields are name, midpoint in mV, slope $b$ in inverse mV, k, tau in seconds, power, and fixed. Zero tau selects instantaneous activation. Otherwise the time constant is tau for fixed gates and $\mathrm{tau}\sqrt{y^*(1-y^*)}$ for variable gates.

The operating point uses steady gates and the constant holding current each membrane requires to balance its currents. Holding currents remain fixed during a perturbation. In the Laplace domain, $s$ is the complex frequency in inverse seconds. With zero initial deviations and $s=\mathrm{i}2\pi f$ for a sinusoid of frequency $f$ Hz, the linear equations are

$$
(sM+K)\,\delta x = b\,\delta u.
$$

The state vector contains voltages and dynamic gate fractions. $M$ has membrane capacitances and gate time constants on its diagonal. $K$ is minus the derivative of the current and gate residuals. For current input, $b$ has a one in the input cell's row. For a voltage clamp, remove the imposed voltage from the unknowns and move its column to the right side with the opposite sign. The input voltage then remains fixed against incoming feedback.

The solver keeps states that the input can affect and that can affect the output. It includes their full diagonal loading. It eliminates an internal state by substituting its equation in every receiving equation, including those that feed back to its inputs. If $D_j$ is the diagonal term at node $j$, eliminating node $k$ adds $J_{jk}J_{ki}/D_k$ to a forward coefficient. For a return to $j$ the same term is subtracted from $D_j$.

In the four-cell example, the imposed RG voltage drives PF, which drives MN. MN excites Renshaw and Renshaw inhibits MN. With indices 0, 1, 2, 3 in that order and $D_i=s C_i+G_i$, substitution gives

$$
\frac{\delta V_2(s)}{\delta V_0(s)}
=\frac{J_{10}J_{21}}{D_1(D_2-J_{23}J_{32}/D_3)}
=\frac{1.2(1.8)}{(0.010s+1.4)(0.005s+1.85+0.75^2/(0.005s+1.25))}.
$$

The Renshaw capacitance and conductance remain in the solution through $D_3$. The example has three poles. A single equivalent resistance and capacitance can only capture a first-order approximation. The native RG to knee MN voltage transfer has a denominator of degree 21 at the worked operating point.

## Read the output

| File | Purpose |
|---|---|
| symbolic.txt | Ordered scalar definitions and the final transfer. Each p is a named algebraic subexpression. J indices give destination then source. |
| single_expression.txt | One SymPy expression with intermediate terms substituted when its size permits. |
| H.txt | Explicit numerator and denominator in descending powers of s for the selected parameters. |
| states.csv | State names, IDs, operating voltages, gate fractions, holding currents, and relevant states. |
| frequency.csv | Full and reduced complex responses, gain, phase, and absolute errors. Phase at zero gain is undefined. |
| transfer.json | Machine-readable equations, parameter values, coefficients, and checks. |
| full.npz | Full K, mass diagonal, state, holding currents, input, output, and full dynamic poles. |

The independent derivative check differentiates the nonlinear residuals by centered differences. The polynomial calculation normalizes the rows to $A=-M^{-1}K$ and $b'=M^{-1}b$ in double precision. For output selector $c$ the numerator follows from $\det(sI-A)-\det(sI-A-b'c^\top)$. Integer scaling and exact common-factor cancellation are applied after normalization. The final exported coefficients have 18 significant digits. Exact cancellation at a chosen point may disappear if a parameter changes.

Stability refers to all free modes of this equilibrium, including modes omitted from the transfer. A stable point can give a negative low-frequency delay $-H'(0)/H(0)$ when different paths oppose each other. That number describes the phase slope near DC. It cannot be interpreted as a burst onset time. A gait cycle requires the nonlinear dynamics or a time-varying linearization along a recorded trajectory. Independent equilibria at several phases can compare local sensitivity but do not establish stride stability.

## Voltages and inverse estimates

Imported networks preserve source parameters by default. For native W2L the worked point sets nonmotor neurons 4.75 mV above rest and motor neurons at −61.25 mV. New JSON neurons default to −60 mV rest, a 20 mV operating span, and a midpoint of −50 mV. The optional --profile fsa20 applies those design values to a copy, shifts reversals and gate midpoints with local resting potential, and retains conductances and time constants. This changes the circuit. Neither the muscle adapter nor a fitted controller is automatically recalibrated.

```powershell
& $py bsolve_ik.py --skip-osim --fk-signs --output-dir D:\temp\human_inverse
& $py -m fsa_transfer.inverse --ik D:\temp\human_inverse\bsolve_out.npz --w2l-static --out D:\temp\inverse_tables
```

[The IK backsolve](../bsolve_ik.py) combines joint motion, measured ground reactions, and inverse dynamics with bounded, regularized muscle recruitment. It evaluates muscle forces at each pose with zero muscle velocity. Its archive now includes signed actuator forces, positive tensile forces, and the passive and full-activation endpoints. A muscle's force depends on its length and the chosen activation. Maximum isometric force times activation alone misses passive tension and the force–length effect.

[The inverse utility](inverse.py) exports muscle_targets.csv with activation, tension in N, and a design target $v_{\rm MN}=v_{\rm rest}+R a$ for a *linear* activation decoder. Specify --rest and --span for another decoder range. This is a desired output for a controller whose decoder follows that rule. The actual activation dynamics may require different excitation. The utility measures time between same-side loading events at 50 N. Supply --belt-speed in m/s and --forward 1 or --forward -1 for the direction along world x. Zero belt speed means confirmed overground motion. Stride length is forward foot displacement plus backward belt travel over the interval.

W2L_static.csv uses the native 12-muscle standing recruitment file and each motor adapter's polynomial. For an interior tension $F$, route length $\ell$, rest length $\ell_0$, series and parallel stiffness $k_s,k_p$, and damping $B_d$, the necessary active contribution in the native Hill model is

$$
F_a=(1+k_p/k_s)F+(B_d/k_s)\dot F-k_p(\ell-\ell_0)-B_d\dot\ell.
$$

Divide by the force–length factor and invert the stimulus sigmoid and motor adapter. The static test sets both derivatives to zero. The Python function hill_inverse also accepts measured velocity and internal tension rate. Clipping, a zero length factor, and multiple real voltage roots need explicit treatment. A force-feasible solution can require a voltage outside the controller's reachable range. No IK data from one body are assigned to another.

