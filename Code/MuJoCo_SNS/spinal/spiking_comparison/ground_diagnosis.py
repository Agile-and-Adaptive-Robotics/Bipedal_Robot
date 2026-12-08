"""Locate the ground divergence from previously saved traces, without simulating."""
import json
import os
import sys
from pathlib import Path
import numpy as np

from run_trial import DEFAULT_OUT, SPINAL, save_json


def replay_swing_gate(folder, loads, tibial_motor, command):
    """Replay the runner's clock from its actual archived neural contact channels."""
    os.environ["CONDA_PREFIX"] = str(Path(sys.executable).parent)
    sys.path.insert(0, str(SPINAL))
    import mujoco
    from runner import _pm_window, apply_harness, apply_start_pose

    model = mujoco.MjModel.from_xml_path(json.loads((folder / "result.json").read_text())["model"])
    data = mujoco.MjData(model)
    mujoco.mj_resetDataKeyframe(model, data, 0)
    apply_start_pose(model, data)
    weight = apply_harness(model, data, kxy=1500.0).body_mass.sum() * 9.81
    gains = json.loads((folder / "settings.json").read_text())["G"]
    phase, prior_load = [0.0, 0.5], [False, False]
    gate = np.zeros(len(loads), dtype=bool)
    swing = np.zeros(len(loads))
    for k, load in enumerate(loads):
        for side in range(2):
            mask = load[side] > 20.0
            if mask and not prior_load[side]:
                phase[side] = 0.0
            elif (
                gains["pm_ws"] > 0.0
                and 0.55 <= phase[side] < 0.62
                and load[1 - side] < 0.15 * weight
            ):
                phase[side] = 0.55
                if side == 1:
                    gate[k] = True
            else:
                phase[side] = (phase[side] + 0.002 / max(gains["pm_T"], 0.3)) % 1.0
            prior_load[side] = mask
        err = ((phase[1] - phase[0]) % 1.0) - 0.5
        phase[1] = (phase[1] - 0.8 * 0.002 * err) % 1.0
        swing[k] = min(1.0, tibial_motor[k] + gains["pm_add"] * _pm_window(phase[1]))
    residual = np.max(np.abs(swing - command))
    # Compare on the unit muscle-command scale, with a 0.01% full-scale bound.
    if residual > 1e-4:
        raise ValueError(f"Swing replay and recorded muscle command differ by {residual}")
    return gate, float(residual)


def signals(folder):
    with np.load(folder / "body.npz") as body, np.load(folder / "neural.npz") as neural, np.load(
        folder / "foot_load.npz"
    ) as feet:
        t = body["t"]
        assert np.array_equal(t, feet["t"])
        names = neural["names"].tolist()
        v = neural["trace"]

        def activation(name):
            return np.clip(v[:, names.index(name)] / 5.0, 0.0, 1.0)

        tibial_motor = activation("MN_tib_ant_l")
        ankle_command = body["act"][:, body["key_acts"].tolist().index("tib_ant_l")]
        gate, residual = replay_swing_gate(folder, body["contact"], tibial_motor, ankle_command)
        return t, dict(
            left_rg_ext=activation("RG_E_l"),
            left_pf_ext=activation("PF_E1_l"),
            left_pf_flex=activation("PF_F1_l"),
            left_tibial_motor=tibial_motor,
            left_added_swing=ankle_command - tibial_motor,
            left_load_N=feet["upward_N"][:, 1],
            left_knee_deg=body["q"][:, body["key_joints"].tolist().index("knee_angle_l")],
            gate_held=gate,
            swing_replay_max_error=residual,
        )


def diagnose(root):
    t, g = signals(root / "ground/first/graded")
    ts, s = signals(root / "filter_5_offset_4.99/ground/first/spiking")
    assert np.array_equal(t, ts)
    thresholds = dict(
        left_rg_ext=0.15,
        left_pf_ext=0.15,
        left_load_N=50.0,
        left_added_swing=0.05,
        left_knee_deg=5.0,
    )
    differences = {}
    for name, threshold in thresholds.items():
        large = np.abs(g[name] - s[name]) > threshold
        valid = np.convolve(large.astype(int), np.ones(5, dtype=int), mode="valid") == 5
        after_release = np.flatnonzero(valid & (t[: len(valid)] >= 0.6))
        differences[name] = dict(
            threshold=threshold,
            dwell_ms=10,
            first_s=float(t[after_release[0]]) if after_release.size else None,
        )
    rows = {}
    for mode, m in (("graded", g), ("spiking", s)):
        walk = (t >= 8) & (t < 13)
        rows[mode] = dict(
            left_pf_ext_at_2p4=float(m["left_pf_ext"][1200]),
            left_pf_flex_at_2p4=float(m["left_pf_flex"][1200]),
            max_left_tibial_motor_8_13=float(m["left_tibial_motor"][walk].max()),
            max_left_added_swing_8_13=float(m["left_added_swing"][walk].max()),
            left_gate_hold_fraction_8_13=float(m["gate_held"][walk].mean()),
            swing_replay_max_error=m["swing_replay_max_error"],
            frac_left_added_swing_gt_0p01_8_13=float(np.mean(m["left_added_swing"][walk] > 0.01)),
            left_knee_range_deg_8_13=float(np.ptp(m["left_knee_deg"][walk])),
            left_min_load_8_13=float(m["left_load_N"][walk].min()),
        )
    target = root / "ground_followup"
    target.mkdir(exist_ok=True)
    save_json(target / "divergence.json", dict(differences=differences, values=rows))


if __name__ == "__main__":
    diagnose(DEFAULT_OUT)
