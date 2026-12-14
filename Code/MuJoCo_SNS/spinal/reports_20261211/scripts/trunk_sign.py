"""Direction of each trunk muscle's torque on the sagittal trunk joint, in the model a trial used.

    D:\\Anaconda\\envs\\myo\\python.exe trunk_sign.py <trial name> [trial name ...]

The trial's own saved model (model.mjb) is put in the trial's first recorded standing pose. Each trunk muscle is then
activated alone and the torque it puts on the lumbar extension joint is read. Also prints the passive forces on that
joint and the gravity torque.
"""
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
for name in sys.argv[1:]:
    p = HERE / name
    m = mujoco.MjModel.from_binary_path(str(p / "model.mjb"))
    d = mujoco.MjData(m)
    a = np.load(str(p / "config.aligned.npz"), allow_pickle=False)
    b = np.load(str(p / "config.npz"), allow_pickle=False)
    kb = int(np.argmax(a["t"] >= 1.0))
    d.qpos[:] = a["qpos"][kb]
    names = [mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_ACTUATOR, i) for i in range(m.nu)]
    dof = int(m.joint("lumbar_extension").dofadr[0])
    print(f"\n{name}: joint {np.degrees(d.qpos[m.joint('lumbar_extension').qposadr[0]]):.1f} deg at t=1.0; gravity and passive torque on the joint {0.:.1f}")
    mujoco.mj_forward(m, d)
    print(f"  gravity torque on the joint {d.qfrc_bias[dof]:8.2f} N m, passive {d.qfrc_passive[dof]:8.2f} N m (positive drives the coordinate up)")
    k0 = int(np.argmax(b["t"] >= 1.0))
    act = np.mean(b["ctrl"][k0 - 250:k0 + 250], axis=0)
    total = 0.
    for n in ("ercspn_r", "ercspn_l", "intobl_r", "intobl_l", "extobl_r", "extobl_l", "psoas_r", "psoas_l"):
        i = names.index(n)
        mujoco.mj_forward(m, d)
        d.act[:] = 0.
        d.act[i] = 1.
        d.ctrl[:] = 0.
        d.ctrl[i] = 1.
        mujoco.mj_forward(m, d)
        f = float(d.actuator_force[i])
        q = float(d.qfrc_actuator[dof])
        print(f"  {n:9s} force at full activation {f:8.1f} N, torque on the trunk joint {q:8.2f} N m, recorded activation {act[i]:.2f} -> {q * act[i]:7.2f} N m")
        total += q * act[i]
    print(f"  recorded muscles together: {total:.2f} N m; with gravity: {total + float(d.qfrc_bias[dof]):.2f} N m (positive would stand the trunk up)")
