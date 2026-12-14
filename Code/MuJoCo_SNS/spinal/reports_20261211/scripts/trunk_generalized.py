"""Recorded passive and applied generalized forces on the trunk joints.

    D:\\Anaconda\\python.exe trunk_generalized.py <trial name> [trial name ...]

For each trial: every model coordinate whose recorded applied or passive force ever exceeds 1 N or 1 N m, with the
largest values; then, at times 1.0 to 3.0 s in steps of 0.25 s, the recorded forces on the three lumbar joints.
"""
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
XML = r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml"
mj = mujoco.MjModel.from_xml_path(XML)
NAME = {}
for j in range(mj.njnt):
    name = mujoco.mj_id2name(mj, mujoco.mjtObj.mjOBJ_JOINT, j)
    for k in range(mj.jnt_dofadr[j], mj.jnt_dofadr[j] + (3 if mj.jnt_type[j] == mujoco.mjtJoint.mjJNT_BALL else 1)):
        NAME[k] = name
LUM = [("lumbar_bending", 0), ("lumbar_rotation", 1), ("lumbar_extension", 2)]
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
for name in sys.argv[1:]:
    a = np.load(str(HERE / name / "config.aligned.npz"), allow_pickle=False)
    t, ap, pa = a["t"], a["applied"], a["passive"]
    big = [(k, float(np.abs(ap[:, k]).max()), float(np.abs(pa[:, k]).max())) for k in range(ap.shape[1]) if max(np.abs(ap[:, k]).max(), np.abs(pa[:, k]).max()) > 1.]
    print(f"\n{name}: coordinates with recorded applied or passive force above 1:")
    for k, x, y in sorted(big, key=lambda z: -max(z[1], z[2])):
        print(f"  dof {k:3d} {NAME.get(k)}: applied up to {x:8.1f}, passive up to {y:8.1f}")
    dof = {n: [k for k, v in NAME.items() if v == n][0] for n, _ in LUM}
    for tt in np.arange(1.0, 3.01, 0.25):
        kk = int(np.argmax(t >= tt))
        parts = [f"{n[7:]:9s} angle {np.degrees(a['lumbar_angles'][kk][e]):7.1f} applied {ap[kk, dof[n]]:8.2f} passive {pa[kk, dof[n]]:7.2f} speed {a['qvel'][kk, dof[n]]:7.3f}" for n, e in LUM]
        print(f"t {tt:4.2f} " + " | ".join(parts))
