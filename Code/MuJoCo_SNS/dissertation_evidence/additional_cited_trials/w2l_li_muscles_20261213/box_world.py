"""Scratch: world-frame extents of every box in two models at their spawn keyframes (read-only).
    D:\\Anaconda\\envs\\myo\\python.exe -I box_world.py <xml> [<xml> ...]"""
import sys

import mujoco
import numpy as np

for path in sys.argv[1:]:
    m = mujoco.MjModel.from_xml_path(path)
    d = mujoco.MjData(m)
    if m.nkey:
        mujoco.mj_resetDataKeyframe(m, d, 0)
    mujoco.mj_forward(m, d)
    print("==", path.split("\\")[-1].split("/")[-1], "key" if m.nkey else "qpos0")
    for g in range(m.ngeom):
        if m.geom_type[g] != mujoco.mjtGeom.mjGEOM_BOX:
            continue
        n = mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_GEOM, g)
        R = d.geom_xmat[g].reshape(3, 3)
        h = m.geom_size[g]
        ext = 2 * (np.abs(R) @ h)                           # world extent along x, y, z
        # world direction of the longest local axis
        k = int(np.argmax(h))
        axis_world = R[:, k]
        print("  %-14s local half %s  world extent x %.3f y %.3f z %.3f  long axis -> world %s  center %s" % (
            n, np.round(h, 4).tolist(), ext[0], ext[1], ext[2], np.round(axis_world, 2).tolist(), np.round(d.geom_xpos[g], 3).tolist()))
    for jn in ("hip_L", "knee_L", "ankle_L"):
        j = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, jn)
        print("  joint %-8s world pos %s  world axis %s" % (jn, np.round(d.xanchor[j], 4).tolist(), np.round(d.xaxis[j], 3).tolist()))
