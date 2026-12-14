"""Verify the named W2L transfer against the original nonlinear neural integrator."""
import argparse
import hashlib
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

from .network import SPINAL, W2L, load_network
from .report import save, write_json


def native_sinusoid(t, folder, hz=1, amplitude=.001):
    """Simulate all cells, sampling every 2 ms. Only this experiment uses the native kernel."""
    home = SPINAL/"virtual_walker_20261031"
    sys.path.insert(0, str(home))
    import native_kernel as kernel
    audit = json.loads((home/"runs/W2L_VirtualWalker_Newer/IMPORT_AUDIT.json").read_text())
    digest = hashlib.sha256(W2L.read_bytes()).hexdigest()
    if digest != audit["source_sha256"]:
        raise ValueError("Source network changed since its import audit")
    c = kernel.NativeController(W2L, audit["muscles"])
    if c.names != t.lin.network.names:
        raise ValueError("Unexpected neuron order")
    np.testing.assert_allclose(c.tonic, t.lin.network.bias)
    np.testing.assert_allclose(c.dt, .0002)
    active = np.flatnonzero(c.params[:, 3])
    n = len(c.names)
    omega = 2*np.pi*hz
    samples = np.arange(1, 7501)*.002
    stimulus = np.cos(omega*np.arange(75000)*c.dt)
    traces = []
    for sign in [1., -1.]:
        c.v[:] = t.lin.state[:n]
        c.m[active], c.h[active] = t.lin.state[n:].reshape(-1, 2).T
        c.applied[:] = t.lin.holding
        trace = []
        for k, u in enumerate(stimulus):
            if t.clamp:
                c.v[t.i] = t.lin.state[t.i]+sign*amplitude*u
            else:
                c.applied[t.i] = t.lin.holding[t.i]+sign*amplitude*u
            kernel.neural_steps(c.v, c.m, c.h, c.newv, c.gs, c.gi, c.params, c.edges,
                                c.tonic, c.applied, c.dt*1000, 1)
            if (k+1) % 10 == 0:
                trace.append(c.v[t.j])
        if not np.isfinite(trace).all():
            raise ValueError("Nonfinite output")
        traces.append(np.asarray(trace))
        np.savez_compressed(folder/("positive.npz" if sign > 0 else "negative.npz"),
                            t_s=samples, output_mV=trace, signed_amplitude=sign*amplitude, Hz=hz)
    return compare(t, folder, c.dt, digest, hz, amplitude, samples, traces)


def compare(t, folder, dt, digest, hz, amplitude, samples, traces):
    omega = 2*np.pi*hz
    n = len(t.lin.network.names)
    delta = (traces[0]-traces[1])/(2*amplitude)
    mask = samples > 10.
    native = 2*np.mean(delta[mask]*np.exp(-1j*omega*samples[mask]))
    prediction = t.evaluate(1j*omega)
    # Each native update is an exponential step with conductances evaluated at
    # the start of the substep. At equilibrium its exact derivative is I - diag(w) K.
    lin = t.lin
    v = np.arange(len(lin.state)) < n
    rate = lin.K.diagonal()/lin.mass
    if np.any(lin.network.synapses[:, 0] == lin.network.synapses[:, 1]):
        raise ValueError("This separate discrete check requires no autapses")
    w = -np.expm1(-dt*rate)/lin.K.diagonal()
    assert np.all(lin.K.diagonal()[~v] == 1.)
    free = t.free
    step = lin.K[np.ix_(free, free)] + np.diag(np.expm1(1j*omega*dt)/w[free])
    discrete = np.linalg.solve(step, t.b[free])[np.flatnonzero(free == t.j)[0]]
    # Reuse the scalar reduction with (z - 1)/w_i in place of s M_i.
    # Check first-order convergence of this update to the continuous transfer.
    convergence = []
    for divisor in (1, 2, 4, 8, 16):
        h = dt/divisor
        weights = -np.expm1(-h*rate)/lin.K.diagonal()
        alt = replace(lin, mass=1/weights).transfer(lin.labels[t.i], lin.labels[t.j], t.drive)
        predicted = alt.evaluate(np.expm1(1j*omega*h))
        if divisor == 1:
            np.testing.assert_allclose(predicted, discrete, atol=1e-10, rtol=1e-10)
        convergence.append([h, abs(predicted-prediction)/abs(prediction)])
    assert convergence[-1][1] < convergence[0][1]/14
    def wave(gain):
        return np.real(gain*np.exp(1j*omega*samples))
    np.savetxt(folder/"time.csv", np.column_stack((samples, delta, wave(prediction),
                                                 wave(discrete), traces[0], traces[1])),
               delimiter=",", header="time_s,native_central_gain,continuous_steady_gain,"
               "discrete_steady_gain,output_positive_mV,output_negative_mV", comments="")
    result = dict(source_sha256=digest, drive=t.drive, units="mV/mV" if t.clamp else "mV/nA",
                  amplitude=amplitude, frequency_Hz=hz, sample_s=.002, native_step_s=dt,
                  comparison_s=[10, 15], nonlinear_gain=abs(native), symbolic_gain=abs(prediction),
                  discrete_gain=abs(discrete), nonlinear_phase_deg=np.angle(native, deg=True),
                  symbolic_phase_deg=np.angle(prediction, deg=True),
                  continuous_relative_complex_error=abs(prediction-native)/abs(native),
                  continuous_within_half_percent=bool(abs(prediction-native) <= .005*abs(native)),
                  step_s_and_relative_error_vs_continuous=convergence,
                  discrete_relative_complex_error=abs(discrete-native)/abs(native))
    write_json(folder/"nonlinear.json", result)
    np.testing.assert_allclose(discrete, native, rtol=1e-5, atol=1e-9)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--fitted", type=Path, help="Optional separate 20-muscle W2L .npz")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    def record(label, result):
        print(label, result, flush=True)
        with (args.out/"CHECKPOINT.md").open("a", encoding="utf-8") as f:
            f.write(f"- {label} verified. {json.dumps(result)}\n")
    lin = load_network().linearize()
    for drive in ["voltage", "current"]:
        folder = args.out/drive
        t = lin.transfer("R RG flx", "R Knee MN flx", drive)
        record(drive, save(t, folder, W2L))
        record(drive+" nonlinear", native_sinusoid(t, folder))
    if args.fitted:
        fitted_check(args.fitted, args.out, record)
    plot_checks(args.out)


def plot_checks(out):
    """Render the last two cycles and the signed prediction errors from the saved data."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    plt.rcParams.update({"font.family": "Arial", "font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titleweight": "bold",
                         "axes.labelcolor": "#233747", "text.color": "#233747"})
    fig, ax = plt.subplots(2, 2, figsize=(11, 6.4), sharex=True,
                           gridspec_kw={"height_ratios": [1.6, 1]})
    fig.subplots_adjust(left=.105, right=.975, top=.74, bottom=.13, wspace=.32, hspace=.28)
    fig.text(.034, .94, "W2L   /   Right flexor RG to right knee flexor MN",
             fontsize=18, weight="bold")
    fig.text(.035, .887, "1 Hz input around a held operating point     •     108 neurons and 48 ion gates"
                         "     •     Last two seconds of a 15 s test", fontsize=11)
    for j, (mode, title) in enumerate([("voltage", "RG voltage clamp   ±0.001 mV"),
                                       ("current", "RG current injection   ±0.001 nA")]):
        d = np.loadtxt(out/mode/"time.csv", delimiter=",", skiprows=1)
        time, full, continuous, sampled = d[d[:,0]>=13,:4].T
        top, lower = ax[:,j]
        top.set_title(title, fontsize=13, pad=9)
        top.plot(time, full, color="#20394E", lw=2.4, label="Full nonlinear network")
        top.plot(time, continuous, "--", color="#CC5511", lw=1.6, label="Continuous transfer")
        top.plot(time, sampled, "o", ms=4.6, markevery=40, color="#008877", mfc="white",
                 mew=1.4, label="Transfer at the native time step")
        lower.plot(time, 1000*(continuous-full), "--", color="#CC5511", lw=1.8)
        lower.plot(time, 1000*(sampled-full), "o", markevery=40, ms=4,
                   color="#008877", mew=1.3, mfc="white")
        lower.set_xlabel("Time (s)")
        top.set_ylabel("MN response (µV)")
        lower.set_ylabel("Prediction minus\nfull response (nV)")
        for axis in [top, lower]:
            axis.yaxis.set_major_locator(MaxNLocator(5))
            axis.set_xticks(np.arange(13, 15.1, .5))
            axis.set_xlim(13, 15)
            axis.grid(color="#DEE5E9", lw=.7)
            axis.set_axisbelow(True)
    fig.legend(*ax[0,0].get_legend_handles_labels(), loc="center", bbox_to_anchor=(.5,.837),
               ncol=3, frameon=False)
    fig.savefig(out/"W2L_transfer.png", dpi=155)
    plt.close(fig)
    (out/"W2L_transfer.alt.txt").write_text(
        "Right knee flexor MN responses to small sinusoidal changes at the right RG. "
        "The upper panels show overlapping full and reduced responses. The lower panels "
        "resolve the continuous approximation error. The native-step error is near zero.", encoding="utf-8")


def fitted_check(fitted, out, record):
    network = load_network(fitted)
    pf, rg, mn = "RH_K&A PF F", "RH_RG HC F", "RH_Knee MN F"
    syn = network.synapses
    row, = syn[(syn[:, 0] == network.index(pf)) & (syn[:, 1] == network.index(mn))]
    point = {pf: float(row[3:5].mean())}
    write_json(out/"fitted_point.json", point)
    lin = network.linearize(point)
    # Distinguish a gate outside its range from a missing directed connection.
    reached = {network.index(rg)}
    while True:
        update = reached | {int(j) for i, j, g, *_ in syn if i in reached and g > 0}
        if update == reached:
            break
        reached = update
    structural = {"input": rg, "output": mn, "path": network.index(mn) in reached,
                  "reachable": [network.names[i] for i in sorted(reached)]}
    write_json(out/"fitted_connectivity.json", structural)
    record("20-muscle structural connectivity", structural)
    for name, key in [(pf, "fitted_PF"), (rg, "fitted_RG")]:
        record(key, save(lin.transfer(name, mn), out/key, fitted))


if __name__ == "__main__":
    main()

