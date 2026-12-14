"""Separate inverse calculations for a bsolve_ik recording and native W2L Hill muscles."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import expit, logit

from .network import SPINAL, load_network
from .report import write_json


def force_targets(archive, out, rest=-60., span=20., belt_speed=None, forward=1):
    """Extract per-muscle tension, recruitment, design targets, and same-foot loading intervals.

    belt_speed is a nonnegative backward speed in m/s. Use zero for confirmed overground data.
    forward is the sign of progression along the model's world x axis.
    """
    if (forward not in (-1, 1) or (belt_speed is not None and
            (not np.isfinite(belt_speed) or belt_speed < 0))):
        raise ValueError("Check belt speed and direction of progression")
    if not np.isfinite([rest, span]).all() or span <= 0:
        raise ValueError("Supply finite rest and positive span in mV")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with np.load(archive, allow_pickle=False) as d:
        if "tension_N" not in d.files:
            raise ValueError("This older archive lacks force data. Use the updated bsolve_ik.py.")
        t, activation, force = d["t"], d["acts"], d["tension_N"]
        if not (np.all(np.diff(t)>0) and np.isfinite(force).all()
                and np.all((activation >= 0) & (activation <= 1))):
            raise ValueError("Invalid IK time, tension, or activation")
        f0, f1 = d["passive_actuator_force_N"], d["full_actuator_force_N"]
        check = -(f0+(f1-f0)*activation)
        np.testing.assert_allclose(force, check, rtol=1e-8, atol=1e-8)
        target = rest + span*activation
        with (out/"muscle_targets.csv").open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["time_s", "muscle", "activation", "tension_N", "passive_tension_N",
                        "active_tension_N", "linear_design_target_mV", "frame_torque_residual_ratio"])
            for k, time in enumerate(t):
                for m, name in enumerate(d["act_names"]):
                    w.writerow([time, name, activation[k,m], force[k,m], -f0[k,m],
                                force[k,m]+f0[k,m], target[k,m], d["res_norm"][k]])
        result = dict(source=str(archive), frames=len(t), muscles=activation.shape[1],
                      mean_torque_residual_ratio=float(d["res_norm"].mean()),
                      max_affine_force_error_N=float(abs(force-check).max()),
                      target_rest_mV=rest, target_span_mV=span, belt_speed_m_s=belt_speed,
                      forward_x_sign=forward, event="first recorded frame above 50 N", strides=[])
        for j, side in enumerate(d["calcaneus_sides"]):
            high = d["vertical_grf_N"][:, j] > 50.
            hits = np.flatnonzero(high[1:] & ~high[:-1])+1
            for a, b in zip(hits, hits[1:]):
                period = t[b]-t[a]
                dx = d["calcaneus_x_m"][b, j]-d["calcaneus_x_m"][a, j]
                length = None if belt_speed is None else forward*dx + belt_speed*period
                result["strides"].append(dict(side=side, start_s=t[a], end_s=t[b],
                          period_s=period, world_dx_m=dx, stride_length_m=length))
        write_json(out/"inverse.json", result)
        return result


def hill_inverse(muscle, coefficients, length_m, force_N, velocity_m_s=0., force_rate_N_s=0.):
    """Return all real interior MN targets for a source LinearHillMuscle, in mV.

    The caller must provide internal tension and its derivative for a dynamic calculation.
    A clipped external force does not in general determine an internal tension.
    """
    if not np.isfinite([length_m, force_N, velocity_m_s, force_rate_N_s]).all():
        raise ValueError("Nonfinite state")
    if not 0 < force_N < muscle["maximum_tension"]:
        raise ValueError("Clipped or infeasible force. No unique interior target.")
    d = length_m-muscle["resting_length"]
    shape = max(0., 1-(d/muscle["lwidth"])**2)
    kpe, kse, damping = muscle["kpe"], muscle["kse"], muscle["B"]
    A, B, C, D = muscle["stimulus"]
    required = (1+kpe/kse)*force_N + damping/kse*force_rate_N_s-kpe*d-damping*velocity_m_s
    if shape <= 0 or required <= 0 or B == 0 or C == 0:
        raise ValueError("No interior inverse at this muscle length and load")
    fraction = (required/shape-D)/B
    if not 0 < fraction < 1:
        raise ValueError("Required active tension outside the recruitment range")
    stimulus = A+logit(fraction)/C
    poly = np.array(coefficients, float)
    poly[-1] -= stimulus
    roots = np.roots(poly)
    real = sorted(float(1000*x.real) for x in roots if abs(x.imag) < 1e-10)
    if not real:
        raise ValueError("No real MN voltage produces this stimulus")
    return real


def w2l_static(out):
    """Recompute and check the existing 12-muscle standing recruitment example."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    src = SPINAL/"physics_fidelity/runs/canonical_12II/ik_reference/STATIC_RECRUITMENT.json"
    audit = SPINAL/"virtual_walker_20261031/runs/W2L_VirtualWalker_Newer/IMPORT_AUDIT.json"
    bank = {m["name"]: m for m in json.loads(audit.read_text())["muscles"]}
    net = load_network()
    rows = []
    for rec in json.loads(src.read_text())["recruitment"]:
        binding, = rec["MN_bindings"]
        name = rec["name"]
        muscle = bank[name]
        coeff = binding["adapter_coefficients"]
        rest = net.rest[net.index(binding["name"])]
        length, force = rec["route_length_m"], rec["force_N"]
        voltage, = hill_inverse(muscle, coeff, length, force)
        old, = binding["target_MN_mV"]
        if binding["interpretation"] == "interior":
            np.testing.assert_allclose(voltage, old, atol=1e-7)
        A, B, C, D = muscle["stimulus"]
        d = length-muscle["resting_length"]
        shape = max(0., 1-(d/muscle["lwidth"])**2)
        def forward(mV):
            stim = np.polyval(coeff, mV/1000)
            active = max(0., B*expit(C*(stim-A))+D)
            return float(np.clip((muscle["kpe"]*d+shape*active)/
                                 (1+muscle["kpe"]/muscle["kse"]), 0, muscle["maximum_tension"]))
        err = abs(forward(voltage)-force)
        if err > 1e-8:
            raise AssertionError(name)
        rows.append(dict(muscle=name, motor_neuron=binding["name"], length_m=length,
                         tension_N=force, inverse_mV=voltage, resting_mV=rest,
                         below_rest=bool(voltage < rest), archived_mV=old,
                         archived_rule=binding["interpretation"], reconstruction_error_N=err,
                         tension_at_rest_N=forward(rest)))
    with (out/"W2L_static.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    return dict(source=str(src), max_force_error_N=max(x["reconstruction_error_N"] for x in rows),
                below_rest=[x["motor_neuron"] for x in rows if x["below_rest"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--ik", type=Path)
    parser.add_argument("--w2l-static", action="store_true")
    parser.add_argument("--belt-speed", type=float)
    parser.add_argument("--forward", type=int, choices=[-1, 1], default=1)
    parser.add_argument("--rest", type=float, default=-60.)
    parser.add_argument("--span", type=float, default=20.)
    args = parser.parse_args()
    if not (args.ik or args.w2l_static):
        parser.error("Specify --ik or --w2l-static")
    if args.ik:
        print(force_targets(args.ik, args.out, args.rest, args.span, args.belt_speed, args.forward))
    if args.w2l_static:
        print(w2l_static(args.out))

