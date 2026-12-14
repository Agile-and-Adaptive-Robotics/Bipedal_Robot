"""Human-readable and machine-readable output for a named small-signal experiment."""
import csv
import json
from pathlib import Path

import numpy as np
import sympy as sy
import mpmath as mp


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def save(t, folder, source, profile="source", frequencies=(0, .01, .1, .5, 1, 2, 5, 10, 50, 100),
         polynomial=None):
    """Save all coefficients, internal-state labels, and independent verification."""
    folder = Path(folder)
    folder.mkdir(exist_ok=True, parents=True)
    lin = t.lin
    n = len(lin.network.names)
    jac_error = lin.check_jacobian()
    np.savez_compressed(folder/"full.npz", K=lin.K, mass=lin.mass, state=lin.state,
                        holding_nA=lin.holding, labels=lin.labels, input=t.i, output=t.j,
                        drive=t.drive, active=np.array(t.active, int), poles=t.poles_full)
    with (folder/"states.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["index", "state", "neuron_ID", "equilibrium_mV_or_gate_fraction",
                    "holding_nA", "retained_before_elimination"])
        for k, label in enumerate(lin.labels):
            w.writerow([k, label, lin.network.ids[k] if k < n else "", lin.state[k],
                        lin.holding[k] if k < n else "", k in t.active])
    root = str(t.result)
    definitions = [[str(x), str(v)] for x, v in t.definitions.items()]
    lines = [f"Input: {lin.labels[t.i]} ({t.drive})", f"Output: {lin.labels[t.j]} (voltage)",
             "s = complex Laplace frequency (1/s). H = output perturbation / input perturbation.",
             "C in uF, G in uS, tau in s. J_destination_source = signed local derivative.",
             "p terms are scalar expressions. No internal voltage or gate is an unknown.",
             "", *[f"{x} = {v}" for x, v in definitions], f"H(s) = {root}", "",
             "Local coefficients (see states.csv for indices)",
             *[f"{x} = {v:.17g}" for x, v in t.values.items()]]
    (folder/"symbolic.txt").write_text("\n".join(lines)+"\n", encoding="utf-8")
    # Estimate expression size with shared terms unrolled before expanding.
    # Large recurrent circuits are best read in the dependency order above.
    size = {}
    for key, expr in [*t.definitions.items(), (None, t.result)]:
        size[key] = sum(size.get(atom, 1) for atom in sy.preorder_traversal(expr))
    if size[None] < 30000:
        (folder/"single_expression.txt").write_text(str(t.symbolic())+"\n", encoding="utf-8")
    data = dict(source=str(source), profile=profile, drive=t.drive, input=lin.labels[t.i],
                output=lin.labels[t.j], input_ID=lin.network.ids[t.i], output_ID=lin.network.ids[t.j],
                units="mV/mV" if t.clamp else "mV/nA", neurons=n, synapses=len(lin.network.synapses),
                full_states=len(lin.state), dynamic_states=len(t.free), relevant_states=len(t.active),
                max_jacobian_error=jac_error, largest_real_pole_per_s=(
                    float(t.poles_full.real.max()) if len(t.free) else None),
                stable=bool(np.all(t.poles_full.real < 0)), single_expression=size[None]<30000,
                definitions=definitions,
                coefficients={str(x): val for x, val in t.values.items()}, H=root)
    poly = len(t.active) <= 100 if polynomial is None else polynomial
    if poly:
        N, D = t.polynomial
        num, den = [[str(sy.N(y/D.LC(), 18)) for y in p.all_coeffs()] for p in (N, D)]
        data.update(numerator_descending=num, denominator_descending=den,
                    denominator_degree=int(D.degree()))
        def terms(coeff):
            return " + ".join(f"({value})*s**{len(coeff)-1-i}"
                              for i, value in enumerate(coeff) if value != "0") or "0"
        (folder/"H.txt").write_text(f"H(s) = N(s) / D(s)\nN(s) = {terms(num)}\n"
                                    f"D(s) = {terms(den)}\n", encoding="utf-8")
    rows = []
    for f in frequencies:
        z = 2j*np.pi*f
        expected = t.full(z)
        result = t.evaluate(z)
        np.testing.assert_allclose(result, expected, atol=2e-10, rtol=2e-9)
        err = None
        if poly:
            with mp.workdps(45):
                val = complex(mp.polyval(list(map(mp.mpf, num)), z) /
                              mp.polyval(list(map(mp.mpf, den)), z))
            err = abs(val - expected)
            np.testing.assert_allclose(val, expected, atol=2e-10, rtol=2e-9)
        rows.append([f, result.real, result.imag, abs(result), np.angle(result, deg=True),
                     expected.real, expected.imag, abs(result-expected), err])
    with (folder/"frequency.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Hz", "H_real", "H_imag", "gain", "phase_deg", "full_real", "full_imag",
                    "symbolic_abs_error", "polynomial_abs_error"])
        w.writerows(rows)
    dc = t.evaluate(0).real
    # -H'(0)/H(0). No claim of a positive propagation time for a sign-changing response.
    slope_delay = None
    if dc and data["stable"]:
        free = t.free
        if t.direct:
            slope_delay = 0.
        else:
            K = lin.K[np.ix_(free, free)]
            x = np.linalg.solve(K, t.b[free])
            dx = np.linalg.solve(K, lin.mass[free]*x)
            slope_delay = float(dx[np.flatnonzero(free == t.j)[0]]/dc)
    data.update(dc_gain=dc, low_frequency_delay_s=slope_delay, frequencies_Hz=list(frequencies),
                max_symbolic_error=max(row[-2] for row in rows),
                max_polynomial_error=max(row[-1] for row in rows) if poly else None)
    write_json(folder/"transfer.json", data)
    return {k: v for k, v in data.items() if k not in (
        "definitions", "coefficients", "H", "numerator_descending", "denominator_descending")}

