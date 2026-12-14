"""Print the rig record and the trunk-muscle strength in the model a trial actually used.

    D:\\Anaconda\\envs\\myo\\python.exe rig_check.py <trial name> [trial name ...]
"""
import json
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
for name in sys.argv[1:]:
    p = HERE / name
    for f in ("config.rig.json", "config.trunk_layer.json"):
        q = p / f
        if q.exists():
            print(f"\n{name} {f}: {q.read_text(encoding='utf-8')[:1500]}")
    m = mujoco.MjModel.from_binary_path(str(p / "model.mjb"))
    names = [mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_ACTUATOR, i) for i in range(m.nu)]
    fmax = np.array([m.actuator_gainprm[i][2] for i in range(m.nu)])
    print(f"\n{name} model: {m.nu} actuators; maximum force: legs {fmax[[i for i, n in enumerate(names) if n.split('_')[-1] in ('r', 'l') and not n.startswith(('ercspn', 'intobl', 'extobl'))]].min():.0f} to "
          f"{fmax.max():.0f} N; trunk " + ", ".join(f"{n} {fmax[i]:.2f} N" for i, n in enumerate(names) if n.startswith(("ercspn", "intobl", "extobl"))))
    for jn in ("lumbar_extension", "lumbar_bending", "lumbar_rotation", "hip_flexion_r", "knee_angle_r"):
        j = m.joint(jn)
        print(f"  {jn:17s} limited {bool(j.limited[0])} range {np.degrees(m.jnt_range[j.id])} stiffness {m.jnt_stiffness[j.id]:.1f} damping {m.dof_damping[j.dofadr[0]]:.3f}")
