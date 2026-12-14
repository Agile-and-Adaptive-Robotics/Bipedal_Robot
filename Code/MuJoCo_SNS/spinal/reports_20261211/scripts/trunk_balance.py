"""Full torque accounting on the sagittal trunk joint at a recorded instant.

    D:\\Anaconda\\envs\\myo\\python.exe trunk_balance.py <trial name> <time s> [trial name> <time s> ...]

Uses the trial's saved model and its recorded pose, velocity, and controls. Prints what the engine reports on the
lumbar extension joint: muscle torque, gravity, passive, constraint, and the acceleration they produce, next to the
acceleration the record shows.
"""
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
args = sys.argv[1:]
for name, tt in zip(args[0::2], args[1::2]):
    p = HERE / name
    m = mujoco.MjModel.from_binary_path(str(p / "model.mjb"))
    d = mujoco.MjData(m)
    a = np.load(str(p / "config.aligned.npz"), allow_pickle=False)
    b = np.load(str(p / "config.npz"), allow_pickle=False)
    kb = int(np.argmax(a["t"] >= float(tt)))
    k = int(np.argmax(b["t"] >= float(tt)))
    dof = int(m.joint("lumbar_extension").dofadr[0])
    d.qpos[:] = a["qpos"][kb]
    if "qvel" in a.files:
        d.qvel[:] = a["qvel"][kb]
    mujoco.mj_forward(m, d)
    names = [mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_ACTUATOR, i) for i in range(m.nu)]
    qacc_rec = None
    if "qacc" in a.files:
        qacc_rec = a["qacc"][kb]
    print(f"\n{name} t {tt}: joint {np.degrees(d.qpos[m.joint('lumbar_extension').qposadr[0]]):.1f} deg; record has {a.files}")
    print(f"  without muscle force: gravity {d.qfrc_bias[dof]:8.2f}, passive {d.qfrc_passive[dof]:8.2f}, constraint {d.qfrc_constraint[dof]:8.2f} N m")
    d.ctrl[:] = b["ctrl"][k]
    d.act[:] = b["ctrl"][k]
    d.ctrl[:] = np.clip(d.ctrl, 0., 1.)
    d.act[:] = np.clip(d.act, 0., 1.)
    mujoco.mj_forward(m, d)
    parts = {n: float(d.actuator_force[names.index(n)] * d.actuator_moment[names.index(n), dof]) for n in names if abs(d.actuator_moment[names.index(n), dof]) > 1e-5}
    print(f"  with recorded controls taken as activations: muscle torque {d.qfrc_actuator[dof]:8.2f}, gravity {d.qfrc_bias[dof]:8.2f}, passive {d.qfrc_passive[dof]:8.2f}, "
          f"constraint {d.qfrc_constraint[dof]:8.2f} N m -> acceleration {d.qacc[dof]:9.2f} rad/s^2 (recorded {qacc_rec if qacc_rec is None else round(float(qacc_rec[dof]), 2)})")
    for n, v in sorted(parts.items(), key=lambda kv: -abs(kv[1])):
        print(f"    {n:9s} torque {v:8.2f} N m")
    print(f"  equality constraints {m.neq}, gravity {m.opt.gravity}, body forces xfrc on torso {d.xfrc_applied[m.body('torso').id]}, pelvis {d.xfrc_applied[m.body('pelvis').id]}")
