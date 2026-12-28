"""Scratch: world direction of each local axis of the leg bodies, and the box dims along them, in two models.
    D:\\Anaconda\\envs\\myo\\python.exe -I frames.py <xml> <xml>"""
import sys

import mujoco
import numpy as np

np.set_printoptions(precision=2, suppress=True)
for path in sys.argv[1:]:
    m = mujoco.MjModel.from_xml_path(path)
    d = mujoco.MjData(m)
    # same pose in both: root upright at the origin, every hinge at zero, so only the body frames differ
    d.qpos[:] = 0.0
    d.qpos[3] = 1.0
    d.qpos[2] = 1.0
    mujoco.mj_forward(m, d)
    print("==", path.split("/")[-1].split("\\")[-1])
    for n in ("Root", "femur_L", "tibia_L", "foot_L", "toe_L", "foot_L_contact", "toe_L_contact"):
        b = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_BODY, n)
        g = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_GEOM, n)
        R = d.xmat[b].reshape(3, 3)                     # columns = world direction of local x, y, z
        h = m.geom_size[g]
        # world extent contributed by each local axis
        print("  %-14s full %s along local x,y,z; world dirs x %s y %s z %s" % (
            n, (2 * h).tolist(), R[:, 0].tolist(), R[:, 1].tolist(), R[:, 2].tolist()))
    for jn in ("hip_L", "knee_L", "ankle_L", "toe_L"):
        j = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, jn)
        print("  joint %-8s pos %s axis %s" % (jn, d.xanchor[j].tolist(), d.xaxis[j].tolist()))
