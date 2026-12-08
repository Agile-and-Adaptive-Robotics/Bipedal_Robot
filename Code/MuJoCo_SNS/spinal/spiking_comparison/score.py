"""Score saved traces without rerunning a controller. Use physical ground loads."""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
from scipy.signal import find_peaks
from run_trial import DEFAULT_OUT, SPINAL, save_json

sys.path[:0] = [str(SPINAL), str(SPINAL / "virtual_walker_20261031")]
from gait_burst_validation import envelope
import kine_ref


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def periods(times):
    return float(np.median(np.diff(times))) if len(times) >= 3 else None


def within(a, b, limit):
    return a is not None and b is not None and abs(b / a - 1) <= limit


def phase(a, b):
    points = []
    for start, end in zip(a, a[1:]):
        hits = [t for t in b if start <= t < end]
        if len(hits) == 1:
            points.append((hits[0] - start) / (end - start))
    return (
        float(np.angle(np.mean(np.exp(2j * np.pi * np.array(points)))) / (2 * np.pi) % 1)
        if points
        else None
    )


def modulations(gdir, sdir, rg_names):
    signals = []
    for folder in (gdir, sdir):
        with np.load(folder / "neural.npz") as z:
            names = z["names"].tolist()
            signals.append(
                {
                    n: np.convolve(z["trace"][:, names.index(n)], np.ones(50) / 50, mode="same")
                    for n in rg_names
                }
            )
    source, candidate = signals
    results = [{}, {}]
    for n in rg_names:
        prominence = 0.25 * np.ptp(np.percentile(source[n][1000:9951], [5, 95]))
        for result, sig in zip(results, signals):
            peaks = find_peaks(sig[n], prominence=prominence, distance=50)[0]
            times = peaks[(peaks >= 1000) & (peaks <= 9950)] * 0.002
            result[n] = dict(onsets=times.tolist(), period_s=periods(times))
    return results


def data(folder, case):
    meta = read(folder / "result.json")
    z = np.load(folder / "neural.npz")
    names = z["names"].tolist()
    v = z["trace"]
    t = np.arange(len(v)) * 0.002
    start, end = (5, 23) if case == "suspended" else (2, t[-1])
    mask = (t >= start) & (t <= end)
    row = dict(
        finite=bool(np.isfinite(v).all()),
        complete=len(v) == {"ground": 8000, "suspended": 18500, "rhythm": 10000}[case],
        spiking_events=int(z["events"].sum()),
        rg={},
        phases={},
    )
    for n, role in meta["central"].items():
        if role != "rhythm":
            continue
        signal = v[:, names.index(n)]
        times = [on for on, _ in envelope(signal) if start <= on <= end]
        row["rg"][n] = dict(
            onsets=times,
            median_s=periods(times),
            range_mV=[float(signal[mask].min()), float(signal[mask].max())],
        )
    for a, b in (("RG_E_r", "RG_F_r"), ("RG_E_l", "RG_F_l"), ("RG_F_l", "RG_F_r")):
        row["phases"][a + " " + b] = phase(row["rg"][a]["onsets"], row["rg"][b]["onsets"])
    diff = v[:, names.index("RG_E_r")] - v[:, names.index("RG_F_r")]
    peaks = find_peaks(np.r_[0.0, diff], prominence=0.3)[0]
    row["peak_mean_s"] = float(np.mean(np.diff(peaks)) * 0.002) if len(peaks) >= 3 else None
    if case != "rhythm":
        with np.load(folder / "body.npz") as body:
            row["finite"] &= all(
                np.isfinite(body[k]).all()
                for k in ("qfull", "q", "neuro", "com", "ctrl", "contact")
            )
            row["complete"] &= np.array_equal(t, body["t"])
            joints = body["key_joints"].tolist()
            row["joint_range_deg"] = {
                n: float(np.ptp(body["q"][mask, joints.index(n)]))
                for n in ("hip_flexion_r", "knee_angle_r", "hip_flexion_l", "knee_angle_l")
            }
            if case == "ground":
                with np.load(folder / "foot_load.npz") as forces:
                    load = forces["upward_N"]
                    assert np.array_equal(forces["t"], t)
                row["finite"] &= np.isfinite(load).all()
                scores = kine_ref.compare(t, body["q"], body["neuro"], 2.0, contact=load) or {}
                row["kinematic_score"] = scores.get("kine_score")
                row["signed_right_cycle_knee_min_deg"] = scores.get("knee_min_r")
                row["tilt_max_deg"] = float(np.max(abs(body["q"][:, joints.index("pelvis_tilt")])))
                row["fell"] = meta["runner"]["bal_fell"]
                row["legs"] = {}
                for i, side in enumerate(("r", "l")):
                    _, intervals, _, fraction, used, _, _ = kine_ref.sim_side(
                        t, body["q"], body["neuro"], 2.0, side, load
                    )
                    times = intervals if used else []
                    row["legs"][side] = dict(
                        cycles=len(times),
                        intervals_s=list(times),
                        mean_s=float(np.mean(times)) if times else None,
                        contact_fraction=fraction,
                    )
    row["finite"] = bool(row["finite"])
    row["complete"] = bool(row["complete"])
    return (
        row,
        meta,
        np.clip(v[mask, : len(meta["central"])] / 5.0, 0.0, 1.0),
        v[mask, len(meta["central"]) :],
        z["commands"],
    )


def compare_repeat(first, second):
    if not (second / "result.json").exists():
        return None
    checks = {}
    for a in sorted(first.glob("*.npz")):
        with np.load(a) as x, np.load(second / a.name) as y:
            checks[a.name] = x.files == y.files and all(
                x[k].dtype == y[k].dtype
                and x[k].shape == y[k].shape
                and x[k].tobytes() == y[k].tobytes()
                for k in x
            )
    return checks


def score(root, case, graded_root=None):
    gdir = (graded_root or root) / case / "first/graded"
    sdir = root / case / "first/spiking"
    g, gm, gc, gn, gu = data(gdir, case)
    s, sm, sc, sn, su = data(sdir, case)
    same = all(
        gm[k] == sm[k]
        for k in (
            "model_sha256",
            "central",
            "initial_voltage_sha256",
            "conductances_sha256",
            "trace_names",
            "command_names",
        )
    )
    same &= np.array_equal(gu, su) and read(gdir / "settings.json") == read(sdir / "settings.json")
    same &= gm.get("diagnostic") == sm.get("diagnostic")
    if case == "ground":
        # This snapshot is taken at release. ctrl is already the controller's
        # output after the identical pinned preparation, not an initial input.
        starts = [read(d / "start_0.json") for d in (gdir, sdir)]
        for start in starts:
            del start["ctrl"]
        same &= starts[0] == starts[1]
    if not same:
        raise ValueError("Mismatch in source, settings, drive, or starting state")
    err = float(np.sqrt(np.mean((gc - sc) ** 2)))
    checks = dict(
        complete=g["complete"] and s["complete"],
        finite=g["finite"] and s["finite"],
        events=s["spiking_events"] > 0,
    )
    objective = None
    if case == "rhythm":
        checks["absolute_burst_regime"] = all(
            abs(len(r["onsets"]) - len(s["rg"][n]["onsets"])) <= 1 for n, r in g["rg"].items()
        )
        a, b = modulations(gdir, sdir, g["rg"])
        g["modulation"], s["modulation"] = a, b
        checks["periods"] = all(
            within(r["period_s"], b[n]["period_s"], 0.2)
            and abs(len(r["onsets"]) - len(b[n]["onsets"])) <= 1
            for n, r in a.items()
        )
        errors = [
            abs(np.log(b[n]["period_s"] / r["period_s"]))
            if b[n]["period_s"] and r["period_s"]
            else 2.0
            for n, r in a.items()
        ]
        objective = float(np.mean(errors)) + err
        checks["phase"] = True
        g["modulation_phase_cycles"], s["modulation_phase_cycles"] = {}, {}
        for key in g["phases"]:
            first, second = key.split()
            p, q = (phase(x[first]["onsets"], x[second]["onsets"]) for x in (a, b))
            g["modulation_phase_cycles"][key] = p
            s["modulation_phase_cycles"][key] = q
            checks["phase"] &= (
                p is not None and q is not None and abs((p - q + 0.5) % 1 - 0.5) <= 0.1
            )
        checks["waveform"] = err <= 0.2
        pa, pb = g["peak_mean_s"], s["peak_mean_s"]
        checks["b4_peak_interval"] = within(pa, pb, 0.2)
    elif case == "suspended":
        pa, pb = (x["rg"]["RG_E_r"]["median_s"] for x in (g, s))
        checks["period"] = within(pa, pb, 0.35)
        checks["excursion"] = all(
            s["joint_range_deg"][n] >= 0.5 * g["joint_range_deg"][n] > 0
            for n in ("knee_angle_r", "hip_flexion_r")
        )
    else:
        pa, pb = (x["legs"]["r"]["mean_s"] for x in (g, s))
        checks["loaded_cycles"] = bool(any(v["cycles"] for v in g["legs"].values()))
        for side, leg in g["legs"].items():
            other = s["legs"][side]
            checks["cycles_" + side] = (
                bool(leg["cycles"]) == bool(other["cycles"])
                and abs(leg["cycles"] - other["cycles"]) <= 1
            )
            if leg["cycles"]:
                checks["period_" + side] = within(leg["mean_s"], other["mean_s"], 0.2)
        checks["upright"] = not (g["fell"] or s["fell"])
    repeats = {
        mode: compare_repeat(folder, folder.parents[1] / "repeat" / mode)
        for mode, folder in (("graded", gdir), ("spiking", sdir))
    }
    exact = all(v and all(v.values()) for v in repeats.values())
    row = dict(
        case=case,
        graded=g,
        spiking=s,
        central_fraction_rmse=err,
        objective=objective,
        mn_rmse_mV=float(np.sqrt(np.mean((gn - sn) ** 2))),
        matched_inputs_and_model=True,
        periods_s=[pa, pb],
        percent=100 * (pb / pa - 1) if pa and pb else None,
        checks=checks,
        passed=all(checks.values()) and exact,
        repeat_exact=exact,
        repeat_arrays=repeats,
    )
    if case == "rhythm":
        row["slow_modulation_passed"] = exact and all(
            value for name, value in checks.items() if name != "b4_peak_interval"
        )
        row["raw_peak_interval_passed"] = exact and checks["b4_peak_interval"]
    save_json(root / case / "comparison.json", row)
    print(case, row["periods_s"], row["percent"], checks, "repeat", exact)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="+", choices=["rhythm", "suspended", "ground"])
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--graded-root", type=Path)
    args = parser.parse_args()
    for case in args.cases:
        score(args.output, case, args.graded_root)
