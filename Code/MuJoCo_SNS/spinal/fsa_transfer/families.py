"""Gait2392 family examples. Build one family per CLI process because builders share params."""
import copy
import json
import os
from pathlib import Path
import sys

import numpy as np

from .network import SPINAL, from_sns

FAMILIES = ("w2lvar", "s3k", "syn6", "biw2lvar+")
MODEL = (SPINAL.parents[2]/"Solid_Models/OpenSim/Gait2392_Robotbody/mjc"
         /"gait2392_simbody/gait2392_simbody_cvt3.xml")


def snapshot(family, *, four_cell=False):
    """Construct a source snapshot for the console command, without stepping physics."""
    family = family.lower()
    if family not in FAMILIES:
        raise ValueError(f"Unknown Gait2392 family {family}")
    if four_cell and family != "biw2lvar+":
        raise ValueError("The four-cell RF/hamstring fit belongs to BiW2Lvar+")
    os.environ["CONDA_PREFIX"] = str(Path(sys.executable).parent)
    os.environ["AARL_NET"] = family if family in ("syn6", "w2lvar") else ""
    import mujoco
    import build_network

    model = mujoco.MjModel.from_xml_path(str(MODEL))
    acts = [model.actuator(k).name for k in range(model.nu)]
    if len(acts) != 92:
        raise ValueError("Expected the human Gait2392 actuator list")
    info = dict(family=family, actuator_names_from=str(MODEL), controller_step_s=.002,
                source_operating_mV=2.375, mechanical_feedback=False)
    if family == "biw2lvar+":
        sys.path[:0] = [str(SPINAL/"hunt_training"), str(SPINAL/"functional_gait2392")]
        import controller
        options = {"axes": True, "biarticular": True}
        weights = SPINAL/"hunt_training/runs/fitted"
        required = ["pf_weights.json", "mn_weights.json", "reflex_weights.json"]
        if four_cell:
            root = SPINAL/"hunt_training/runs/fourcell_hunt_20261029_v1"
            fit = json.loads((root/"TRAINING_COMPLETE.json").read_text())
            weights = root/"weights"
            required.append("bi_weights.json")
            options.update(weights_directory=str(weights), biarticular_pair_gain=fit["pair_gain"],
                           commissural_gain=fit["commissural_gain"],
                           learn_reciprocal=fit["learned_reciprocal"])
        for name in required:
            if not (weights/name).is_file():
                raise FileNotFoundError(weights/name)
        net = controller.build(acts, dt=.002, options=options)
        # Apply the stored weights as the controller does for a full command.
        # With no pose bound, geometry factors retain their initial values.
        net.apply_weights(1.)
        c = net.compiled
        raw = copy.copy(c.c)
        raw.g_max_non = np.zeros_like(c.c.g_max_non)
        raw.g_max_non[c.post, c.pre] = c.gmax
        tiny = (raw.g_max_non < 0) & (raw.g_max_non >= -np.finfo(float).eps)
        info.update(builder="hunt_training/controller.py", expression_gate=1.,
                    geometry_factor=1., weights=str(weights), options=options, four_cell=four_cell,
                    rounded_to_zero=int(tiny.sum()),
                    minimum_before_rounding_uS=float(raw.g_max_non.min()))
        raw.g_max_non[tiny] = 0.
    else:
        net = build_network.build(acts, dt=.002, interleg=True)
        raw = net.compiled
        info.update(builder=type(net).__name__, weights="builder defaults")
    # idx includes aliases for some families. Use physical neuron order instead.
    pops = net.net.populations
    if any(p["number"] != 1 for p in pops):
        raise ValueError("Expected one neuron per population")
    names = [p["name"] for p in pops]
    if any(net.idx[name] != j for j, name in enumerate(names)):
        raise ValueError("Cell numbering differs from compiled order")
    circuit = from_sns(raw, names, time_unit="s", point_mV=info["source_operating_mV"])
    info.update(neurons=len(names), active_connections=len(circuit.synapses))
    return circuit, info

