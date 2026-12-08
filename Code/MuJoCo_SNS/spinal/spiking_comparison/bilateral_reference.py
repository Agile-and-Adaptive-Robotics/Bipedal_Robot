"""Run and compare spiking copies of the bilateral Gait2392 harness controller."""
import argparse
from contextlib import nullcontext
import os
from pathlib import Path
import socket
import sys
import json
from unittest.mock import patch

from run_trial import SPINAL, checkpoint, save_json


def compare(out):
    from score import compare_repeat
    from bilateral_diagnosis import diagnose
    import numpy as np

    reference = SPINAL / "physics_fidelity/harness_sensitivity/pareto_reference"
    study = json.loads((reference / "verification.json").read_text())
    graded = study["candidates"][study["roles"]["best_angle_at_three_pp"]]["cases"]["nominal_16s"]
    spiking = json.loads((out / "first/result.json").read_text())
    assert spiking["parameters"] == json.loads(
        (reference / "selected/best_angle_at_three_pp.json").read_text()
    )
    checks = compare_repeat(out / "first", out / "repeat")
    assert checks and all(checks.values())
    axon_exact = json.loads((out / "first/axon.json").read_text()) == json.loads(
        (out / "repeat/axon.json").read_text()
    )
    assert axon_exact
    diagnosis = diagnose(out / "first")
    with np.load(reference / "best_angle_at_three_pp_trajectory.npz") as g, np.load(
        out / "first/full.npz"
    ) as s:
        assert np.array_equal(g["t"], s["t"]) and np.array_equal(g["key_joints"], s["key_joints"])
        i = g["t"] >= 2.0
        rmse = np.sqrt(np.mean((g["q"][i] - s["q"][i]) ** 2, axis=0))
        joint_rmse = dict(zip(g["key_joints"].tolist(), rmse.tolist()))
    result = dict(
        graded_cycles=graded["cycles"],
        spiking_cycles=spiking["cycles"],
        graded_stance=graded["stance"],
        spiking_stance=spiking["stance"],
        graded_joint_error_deg=graded["joint_RMSE_deg"],
        spiking_joint_error_deg=spiking["objectives"][0],
        direct_joint_RMSE_deg=joint_rmse,
        spiking_physical=spiking["physical"],
        fresh_arrays=checks,
        fresh_axon_record_exact=axon_exact,
        mean_physical_periods_s=diagnosis["mean_physical_periods_s"],
        max_sagittal_joint_RMSE_deg=diagnosis["max_joint_rmse_deg"],
        matched=diagnosis["matched"],
        graded_provenance=str(reference / "verification.json"),
    )
    save_json(out / "comparison.json", result)
    checkpoint(
        f"Verified fresh bilateral transfer traces and compared with the saved graded fit at {out}."
    )


def run(out, population=1024, filter_ms=.5, tau_s=.05, timestamp_us=0., suppress_early_reset=False,
        graded_output_control=False):
    if (out / "result.json").exists():
        raise FileExistsError(out / "result.json")
    for key in list(os.environ):
        if key.startswith("AARL_") or key == "RUNNER_DUMP_STATE":
            del os.environ[key]
    os.environ["CONDA_PREFIX"] = str(Path(sys.executable).parent)
    os.environ["MPLBACKEND"] = "Agg"
    for key in (
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OMP_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ[key] = "1"
    where = SPINAL / "physics_fidelity/harness_sensitivity"
    sys.path[:0] = [str(SPINAL), str(SPINAL / "virtual_walker_20261031"), str(where)]
    import mujoco
    import params
    import pareto_feedback as study
    import fit_reference_feedback
    import build_network
    import runner
    from gait_central_spiking import install

    if (
        socket.gethostname().lower() != "easteregg2"
        or mujoco.__version__ != "2.3.7"
        or params.DT != 0.002
        or Path(sys.executable) != Path("D:/Anaconda/envs/myo/python.exe")
    ):
        raise RuntimeError("Expected the 2 ms easteregg2 myo environment")
    reference = where / "pareto_reference"
    candidate = study.read(reference / "selected/best_angle_at_three_pp.json")
    anchors = study.read(reference / "anchors.json")
    original_build = build_network.build
    network = None

    def with_axons(*args, **kwargs):
        nonlocal network
        network = install(
            original_build(*args, **kwargs),
            dict(
                architecture="ionic_dendrite_lif_axon",
                population_size=population,
                rg_output_filter_s=filter_ms/1000.,
                axon_membrane_tau_s=tau_s,
                timestamp_us=timestamp_us,
            ),
        )
        if graded_output_control:
            # Causal control only. Keep firing and closed-loop integration, but
            # bypass the axonal readout at every sampling boundary.
            controller = network.compiled
            original_forward = controller.forward
            def diagnostic_forward(x=None):
                original_forward(x)
                controller.V[controller.indices] = controller.inner.c.V[controller.indices]
                if controller.inner.output_onehot:
                    import numpy as np
                    np.take(controller.V, controller.inner.oq, out=controller.inner.output_values)
                    controller.inner.c.outputs = controller.inner.output_values
                else:
                    controller.inner.c.outputs = controller.inner.c.output_voltage_connectivity @ controller.V
                return controller.inner.c.outputs
            controller.forward = diagnostic_forward
        return network

    # Replace only the backend installation in the nominal graded replay.
    suppressed = []
    original_main = runner.main
    def allow_reset(side, t):
        if side == "r" and 3.51 <= t <= 3.54:
            suppressed.append(float(t))
            return False
        return True
    intervention = (patch.object(runner, "main", lambda argv: original_main(argv, allow_premotor_reset=allow_reset))
                    if suppress_early_reset else nullcontext())
    with intervention, patch.object(
        fit_reference_feedback, "use_compact_nonspiking_network", lambda: None
    ), patch.object(build_network, "build", with_axons):
        result = study.one_job((candidate, anchors, out, False, None, True))
    save_json(
        out / "axon.json",
        dict(
            configuration=network.compiled.configuration,
            emitted=network.compiled.total_counts.tolist(),
            rate_floor_hits=network.compiled.floor_hits,
            timing_fallbacks=getattr(network.compiled, "fallbacks", None),
            suppressed_early_right_resets_s=suppressed,
            graded_output_control=graded_output_control,
        ),
    )
    checkpoint(
        f"Saved later bilateral controller axon trial at {out} with {result['cycles']} loading cycles."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--compare", action="store_true")
    parser.add_argument("--population", type=int, default=1024)
    parser.add_argument("--filter-ms", type=float, default=.5)
    parser.add_argument("--tau-s", type=float, default=.05)
    parser.add_argument("--timestamp-us", type=float, default=0.)
    parser.add_argument("--suppress-early-right-reset", action="store_true",
                        help="Diagnostic only: suppress right premotor resets between 3.51 and 3.54 s")
    parser.add_argument("--graded-output-control", action="store_true", help="Diagnostic only: bypass spike transmission")
    args = parser.parse_args()
    if args.compare:
        compare(args.output.resolve())
    else:
        run(args.output.resolve(), args.population, args.filter_ms, args.tau_s, args.timestamp_us,
            args.suppress_early_right_reset, args.graded_output_control)
