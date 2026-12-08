"""Exercise the opt-in API and state continuation for each graded builder."""
import copy
import argparse
import os
from pathlib import Path
import sys

from run_trial import DEFAULT_OUT, SPINAL, checkpoint, save_json

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
os.environ["CONDA_PREFIX"] = str(Path(sys.executable).parent)
sys.path[:0] = [str(SPINAL), str(SPINAL / "virtual_walker_20261031")]
import numpy as np
import mujoco
import build_network
import gait_central_spiking as central
import params
import runner


def check(family, rg_offset=0.0, filter_ms=0.0, output=DEFAULT_OUT):
    os.environ["AARL_NET"] = family if family in ("syn6", "w2lvar") else ""
    params.G["joint_pf"] = float(family == "joint")
    model = mujoco.MjModel.from_xml_path(str(runner.MODEL))
    acts = [model.actuator(i).name for i in range(model.nu)]
    if family in ("functional", "deng", "hunt"):
        sys.path[:0] = [str(SPINAL / "functional_gait2392"), str(SPINAL / "hunt_training")]
        import importlib

        module = importlib.import_module(
            {"functional": "network", "deng": "deng2023_joint_pf", "hunt": "controller"}[family]
        )
        net = module.build(acts, options={"axes": True, "biarticular": True})
    else:
        net = build_network.build(acts)
    names = [pop["name"] for pop in net.net.populations]
    original = net.compiled
    raw = copy.deepcopy(getattr(original, "c", original))
    if hasattr(original, "gmax"):
        raw.g_max_non[original.post, original.pre] = original.gmax
    central.install(net, {"rg_offset_mV": rg_offset, "rg_output_filter_s": filter_ms / 1000.0})
    c = net.compiled
    # A renamed network should select exactly the same physical populations.
    renamed = [f"population{i}" for i in range(len(names))]
    raw.central_roles = {renamed[names.index(n)]: role for n, role in raw.central_roles.items()}
    ids, roles = central.central_populations(raw, renamed)
    assert np.array_equal(ids, c.indices) and np.array_equal(roles, c.is_rg)
    u = net.make_inputs()
    u[net.input_index("DRIVE")] = 2.5
    c.enabled = False
    for _ in range(24):
        raw.forward(u)
        c.forward(u)
        assert np.array_equal(c.V, raw.V)
    c.enabled = True
    for _ in range(64):
        c.forward(u)
    before = c.export_state()
    for _ in range(32):
        c.forward(u)
    after = c.export_state()
    c.import_state(before)
    c.poison_shadow = True
    for _ in range(32):
        c.forward(u)
    rerun = c.export_state()
    assert all(np.array_equal(v, rerun[k]) for k, v in after.items())
    assert c.total_counts.sum() > 0
    row = dict(
        graded_cells=len(names),
        actual_spiking_somas=c.lv.size,
        configuration=c.configuration,
        roles=net.central_roles,
        actual_events=int(c.total_counts.sum()),
        renamed_exact=True,
        disabled_exact_steps=24,
        restored_and_poisoned_exact_steps=32,
    )
    dest = output / "construction"
    dest.mkdir(parents=True, exist_ok=True)
    save_json(dest / (family + ".json"), row)
    checkpoint(
        f"Verified {family} construction ({len(names)} source cells, {c.lv.size} spiking somata), renamed metadata, disabled parity, and poisoned-shadow continuation."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "family", choices=("s3k", "joint", "w2lvar", "syn6", "functional", "deng", "hunt")
    )
    parser.add_argument("--rg-offset", type=float, default=0.0)
    parser.add_argument("--rg-filter-ms", type=float, default=0.0)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    check(args.family, args.rg_offset, args.rg_filter_ms, args.output)
