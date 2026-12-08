"""Verify count-only chemical transmission and continued firing on a disconnected copy."""
import argparse
import os
import sys
from pathlib import Path

from run_trial import SPINAL, checkpoint, save_json

os.environ["CONDA_PREFIX"] = str(Path(sys.executable).parent)
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
sys.path[:0] = [str(SPINAL), str(SPINAL / "virtual_walker_20261031")]

import mujoco
import numpy as np
import build_network
import runner
from gait_central_spiking import install
from gait_spiking_axon import decode_timestamps


def check(out, cells, filter_ms, timestamp_us=0., tau_s=.05):
    model = mujoco.MjModel.from_xml_path(str(runner.MODEL))
    acts = [model.actuator(i).name for i in range(model.nu)]
    config = dict(
        architecture="ionic_dendrite_lif_axon",
        population_size=cells,
        rg_output_filter_s=filter_ms / 1000.0,
        timestamp_us=timestamp_us, axon_membrane_tau_s=tau_s,
    )
    normal, disconnected = (install(build_network.build(acts), config) for _ in range(2))
    a, b = normal.compiled, disconnected.compiled
    b.block_transmission = True
    u = normal.make_inputs()
    u[normal.input_index("DRIVE")] = 2.5
    max_error = 0.0
    if timestamp_us:
        independent_relative = a.relative.copy()
    for _ in range(200):
        before = a.V[a.indices].copy()
        normal.step(u)
        disconnected.step(u)
        if timestamp_us:
            assert np.array_equal((a.stamps >= 0).sum(axis=(1,2)), a.counts)
            decoded = np.empty_like(a.counts, dtype=float)
            decode_timestamps(a.stamps, independent_relative, decoded, a.dt, a.tau, a.carrier, a.gain, a.tick_s)
        else:
            decoded = (a.counts / (cells * a.dt) - a.carrier) / a.gain
        decoded[a.is_rg] += a.memory * (before[a.is_rg] - decoded[a.is_rg])
        max_error = max(max_error, float(np.max(np.abs(decoded - a.V[a.indices]))))
    assert max_error == 0.0 and np.all(b.total_counts > 0)
    from_central = np.isin(b.inner.pre, b.indices)
    assert np.any(from_central)
    opening = np.clip((b.V[b.inner.pre] - b.inner.elo) / b.inner.erange, 0.0, 1.0)
    assert np.all(opening[from_central] == 0.0)
    mn = list(normal.mn_names.values())
    motor_difference = float(
        np.max(np.abs(a.V[[normal.idx[n] for n in mn]] - b.V[[disconnected.idx[n] for n in mn]]))
    )
    assert motor_difference > 0.0
    start = a.export_state()
    for _ in range(32):
        normal.step(u)
    final = a.export_state()
    a.import_state(start)
    for _ in range(32):
        normal.step(u)
    restored = a.export_state()
    assert all(np.array_equal(restored[key], value) for key, value in final.items())
    save_json(
        out / "transmission_check.json",
        dict(
            steps=200,
            restored_exact_steps=32,
            configuration=config,
            spike_reconstruction_error_mV=max_error,
            **({"count_reconstruction_error_mV": max_error} if not timestamp_us else {}),
            muted_events=int(b.total_counts.sum()),
            muted_edges=int(from_central.sum()),
            max_muted_opening=float(opening[from_central].max()),
            max_MN_difference_mV=motor_difference,
        ),
    )
    checkpoint(f"Checked the axonal spike decoder and disconnected central outputs at {out}.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("population", type=int)
    p.add_argument("filter_ms", type=float)
    p.add_argument("--timestamp-us", type=float, default=0.)
    p.add_argument("--tau-s", type=float, default=.05)
    args = p.parse_args()
    check(args.output, args.population, args.filter_ms, args.timestamp_us, args.tau_s)
