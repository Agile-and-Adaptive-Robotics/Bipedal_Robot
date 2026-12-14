"""The trial's own record of trunk-muscle activation, force, and torque.

    D:\\Anaconda\\envs\\myo\\python.exe trunk_record.py <trial name> [trial name ...]

For times 1.0 to 3.0 s in steps of 0.25 s: the recorded lumbar angles, each trunk muscle's recorded command,
activation, and force, its recorded torque on the fore-aft trunk joint, and the sums. The gravity torque on that
joint at each recorded pose is added from the trial's saved model.
"""
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
for name in sys.argv[1:]:
    p = HERE / name
    a = np.load(str(p / "config.aligned.npz"), allow_pickle=False)
    m = mujoco.MjModel.from_binary_path(str(p / "model.mjb"))
    d = mujoco.MjData(m)
    allnames = [mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_ACTUATOR, i) for i in range(m.nu)]
    dof = int(m.joint("lumbar_extension").dofadr[0])
    t = a["t"]
    mus = [str(x) for x in a["muscles"]]
    print(f"\n{name}: torque in N m on the fore-aft trunk joint, positive stands the trunk up")
    for tt in np.arange(1.0, 3.01, 0.25):
        k = int(np.argmax(t >= tt))
        tq = a["trunk_torque"][k].reshape(len(mus), 3)[:, 2]
        d.qpos[:] = a["qpos"][k]
        d.qvel[:] = 0.
        mujoco.mj_forward(m, d)
        grav = -float(d.qfrc_bias[dof])
        parts = [f"{mm}: cmd {a['ctrl'][k, allnames.index(mm)]:.2f} act {a['act'][k, allnames.index(mm)]:.2f} F {a['force'][k, allnames.index(mm)]:6.0f} N, {tq[j]:6.1f}" for j, mm in enumerate(mus)]
        print(f"t {tt:4.2f} trunk {np.degrees(a['lumbar_angles'][k][2]):7.1f} speed {a['qvel'][k, dof]:6.2f} | " + " ; ".join(parts)
              + f" | muscles {tq.sum():7.1f}, gravity {grav:7.1f}, together {tq.sum() + grav:7.1f}")
