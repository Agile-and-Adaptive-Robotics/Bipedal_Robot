"""Run one side of a matched experiment in a clean myo process on easteregg2."""
import argparse
from contextlib import nullcontext
import hashlib
import json
import os
from pathlib import Path
import socket
import sys
import time
import traceback
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
SPINAL = HERE.parent
DEFAULT_OUT = Path("D:/temp/spiking_controller_pairs_20261207")


def save_json(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")
    tmp.replace(path)


def checkpoint(message):
    # One short append per completed worker, including failures.
    for attempt in range(10):
        try:
            with (HERE / "CHECKPOINT.md").open("a", encoding="utf-8") as out:
                out.write(f"\n- {message}\n")
            return
        except PermissionError:
            if attempt == 9:
                raise
            time.sleep(0.1)


def main(args, dest):
    for key in list(os.environ):
        if key.startswith("AARL_") or key == "RUNNER_DUMP_STATE":
            del os.environ[key]
    for key in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ[key] = "1"
    os.environ.update(CONDA_PREFIX=str(Path(sys.executable).parent), MPLBACKEND="Agg")
    sys.path[:0] = [
        str(SPINAL),
        str(SPINAL / "virtual_walker_20261031"),
        str(SPINAL / "physics_fidelity/harness_sensitivity"),
    ]
    os.chdir(SPINAL)
    import numpy as np
    import mujoco
    import params
    import build_network
    import runner
    import gait_central_spiking as central
    from sparse_pairwise_eval import SparsePairwiseForward

    if (
        socket.gethostname().lower() != "easteregg2"
        or mujoco.__version__ != "2.3.7"
        or params.DT != 0.002
        or Path(sys.executable) != Path("D:/Anaconda/envs/myo/python.exe")
    ):
        raise RuntimeError(
            "This comparison requires the easteregg2 myo environment and 2 ms host clock"
        )
    builder = build_network.build
    if args.no_flexor_pulse and args.case != "ground":
        raise ValueError("The contact-reset swing command exists only in the ground trial")
    if args.no_flexor_pulse:
        runner.PREMOTOR_GROUP_GAINS = dict(knee_flex=0.0, ankle_df=0.0, hip_flex=0.0)
    traces, spikes, commands = [], [], []
    axon_model = None
    if not args.axon and (args.timestamp_us or args.axon_tau_s != 0.05):
        raise ValueError("Axon timing and membrane time settings require --axon")
    if args.axon and (
        args.mode != "spiking" or args.rg_offset or args.pf_offset or args.pf_rate_scale != 1.0
    ):
        raise ValueError(
            "Axonal transmission uses its own rate design without November threshold or PF gain tuning"
        )
    metadata = dict(
        case=args.case,
        implementation=args.mode,
        process=os.getpid(),
        model=str(runner.MODEL),
        model_sha256=hashlib.sha256(runner.MODEL.read_bytes()).hexdigest(),
        host_dt=params.DT,
        mujoco=mujoco.__version__,
    )
    if args.no_flexor_pulse:
        metadata["diagnostic"] = "no_contact_reset_flexor_pulse"

    def build(*pos, **kwargs):
        nonlocal axon_model
        net = builder(*pos, **kwargs)
        names = [p["name"] for p in net.net.populations]
        ids, rhythm = central.central_populations(net.compiled, names)
        selected = list(ids) + [net.idx[name] for name in net.mn_names.values()]
        command_ids = [
            i
            for i, p in enumerate(net.inputs)
            if p in ("DRIVE", "POSTURE") or p.startswith(("GAMMA_c_", "ALPHA_c_"))
        ]
        metadata.update(
            populations=len(names),
            connections=len(net.net.connections),
            central=net.central_roles,
            trace_names=[names[i] for i in selected],
            command_names=[net.inputs[i] for i in command_ids],
            initial_voltage_sha256=hashlib.sha256(net.compiled.V.tobytes()).hexdigest(),
            conductances_sha256=hashlib.sha256(net.compiled.g_max_non.tobytes()).hexdigest(),
        )
        if args.mode == "spiking":
            if args.spike_layer != "both":
                net.compiled.central_roles = {
                    name: role
                    for name, role in net.central_roles.items()
                    if role == args.spike_layer
                }
            if args.axon:
                central.install(
                    net,
                    dict(
                        architecture="ionic_dendrite_lif_axon",
                        population_size=args.population,
                        rg_output_filter_s=args.rg_filter_ms / 1000,
                        axon_membrane_tau_s=args.axon_tau_s,
                        timestamp_us=args.timestamp_us,
                    ),
                )
                axon_model = net.compiled
            else:
                central.install(
                    net,
                    dict(
                        rg_offset_mV=args.rg_offset,
                        pf_offset_mV=args.pf_offset,
                        pf_rate_scale=args.pf_rate_scale,
                        population_size=args.population,
                        rg_output_filter_s=args.rg_filter_ms / 1000.0,
                    ),
                )
            metadata["parameters"] = net.compiled.configuration
            metadata["event_names"] = [names[i] for i in net.compiled.indices]
            metadata["spike_layer"] = args.spike_layer
            metadata["cells_per_node"] = net.compiled.lv.shape[1]
        else:
            net.compiled = SparsePairwiseForward(net.compiled)
        step = net.step

        def recorded(u):
            v = step(u)
            if not np.isfinite(v).all():
                raise FloatingPointError(f"Nonfinite neural state at step {len(traces)}")
            traces.append(v[selected].copy())
            commands.append(np.asarray(u)[command_ids].copy())
            if args.mode == "spiking":
                spikes.append(net.compiled.counts.copy())
            return v

        net.step = recorded
        return net

    os.environ["AARL_NPZ"] = str(dest / "body.npz")
    os.environ["RUNNER_DUMP_STATE"] = str(dest / "settings.json")
    if args.case == "rhythm":
        from draw_circuit import effective_tables

        tables = effective_tables("best")
        for attr, key in (("G", "G"), ("TAU", "TAU"), ("W_POSTURE", "WPOST")):
            target = getattr(params, attr)
            target.clear()
            target.update(tables[key])
        for ph in params.W_PF_MN:
            params.W_PF_MN[ph].update(tables["W"][ph])
        save_json(dest / "settings.json", tables)
        model = mujoco.MjModel.from_xml_path(str(runner.MODEL))
        net = build([model.actuator(i).name for i in range(model.nu)], dt=0.002, interleg=True)
        u = net.make_inputs()
        u[net.input_index("DRIVE")] = 2.5
        for _ in range(10000):
            net.step(u)
    else:
        import _curriculum as curriculum

        base = json.loads((SPINAL / "best_walk_params_v10.json").read_text())["multipliers"]
        if args.case == "ground":
            from coupled_muscle_context import use_four_source_muscles

            winner = json.loads(
                (SPINAL / "reports_20260923/s3k_trial34_full_params.json").read_text()
            )["params"]
            curriculum.BASE_MUL = dict(base, renshaw=0.5)
            curriculum.set_stage(4, {**base, **winner, "full_rules": 0.0})
            params.G["full_rules"] = 0.0
            flags = ["--eval", "--drive", repr(winner["drive"])]
            mechanics = use_four_source_muscles(dest, record_activation=True)
            os.environ["AARL_FOOT_FORCE_NPZ"] = str(dest / "foot_load.npz")
        else:
            curriculum.set_stage(
                1, dict(base, drive=2.5, rg_nap_h=0.35, desc_e=1.7, desc_f=1.4, rg_to_pf=2.4)
            )
            flags = [
                "--no-ground",
                "--no-afferents",
                "--no-interleg",
                "--time",
                "20",
                "--drive",
                "2.5",
            ]
            mechanics = nullcontext()
        metadata["flags"] = flags
        # The legacy air runner writes a diagnostic plot to a shared filename.
        from matplotlib.figure import Figure

        savefig = Figure.savefig

        def save_plot(fig, filename, **opts):
            return savefig(fig, dest / Path(filename).name, **opts)

        with mechanics, patch.object(build_network, "build", build), patch.object(
            Figure, "savefig", save_plot
        ):
            outcome = runner.main(flags)
        if outcome:
            metadata["runner"] = {
                k: v for k, v in outcome.items() if type(v) in (float, int, bool) and np.isfinite(v)
            }
    np.savez_compressed(
        dest / "neural.npz",
        trace=traces,
        events=spikes,
        commands=commands,
        names=metadata["trace_names"],
        dt=params.DT,
    )
    metadata["steps"] = len(traces)
    if args.axon:
        metadata["rate_floor_hits"] = axon_model.floor_hits
        metadata["timing_fallbacks"] = getattr(axon_model, "fallbacks", None)
    return metadata


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["rhythm", "suspended", "ground"])
    parser.add_argument("mode", choices=["graded", "spiking"])
    parser.add_argument("repeat", choices=["first", "repeat"])
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--rg-offset", type=float, default=0.0)
    parser.add_argument("--pf-offset", type=float, default=0.0)
    parser.add_argument("--pf-rate-scale", type=float, default=1.0)
    parser.add_argument(
        "--spike-layer",
        choices=["both", "rhythm", "pattern"],
        default="both",
        help="Convert only one layer for a causal intervention, or both for a full central copy.",
    )
    parser.add_argument("--rg-filter-ms", type=float, default=0.0)
    parser.add_argument("--population", type=int, default=16)
    parser.add_argument("--axon-tau-s", type=float, default=.05)
    parser.add_argument("--timestamp-us", type=float, default=0.)
    parser.add_argument(
        "--axon",
        action="store_true",
        help="Use ionic dendrites and axonal spike transmission (counts or event times)",
    )
    parser.add_argument(
        "--no-flexor-pulse",
        action="store_true",
        help="Diagnostic: suppress the external swing boost in the three flexor groups",
    )
    args = parser.parse_args()
    dest = args.output.resolve() / args.case / args.repeat / args.mode
    dest.mkdir(exist_ok=True, parents=True)
    if (dest / "result.json").exists():
        sys.exit("Completed trial already exists: " + str(dest))
    started = time.monotonic()
    try:
        result = main(args, dest)
    except Exception:
        (dest / "failure.log").write_text(traceback.format_exc(), encoding="utf-8")
        checkpoint(f"Failed {args.case} {args.repeat} {args.mode}. See `{dest / 'failure.log'}`.")
        raise
    result["wall_s"] = time.monotonic() - started
    save_json(dest / "result.json", result)
    checkpoint(
        f"Saved {args.case} {args.repeat} {args.mode} ({result['steps']} steps, {result['wall_s']:.1f} s wall) to `{dest}`."
    )
