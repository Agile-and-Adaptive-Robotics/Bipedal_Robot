"""Scratch: physical meaning of a positive joint reading in the corrected model, from geometry only (read-only).
    D:\Anaconda\envs\myo\python.exe -I sign_check.py <xml>"""
import sys
import mujoco
import numpy as np
m = mujoco.MjModel.from_xml_path(sys.argv[1])
J = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)
G = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_GEOM, n)


def pose(**kw):
    d = mujoco.MjData(m)
    d.qpos[3:7] = [0.70710678, 0.70710678, 0.0, 0.0]          # trunk upright (local y up)
    for n, v in kw.items():
        d.qpos[m.jnt_qposadr[J(n)]] = np.radians(v)
    mujoco.mj_forward(m, d)
    return d


def sag(v):
    return "x %+.4f z %+.4f" % (v[0], v[2])


base = dict(hip_L=0.0, knee_L=0.0, ankle_L=-12.5, toe_L=0.0)
d = pose(**base)
hip, knee, ank = d.xanchor[J("hip_L")], d.xanchor[J("knee_L")], d.xanchor[J("ankle_L")]
print("base (hip 0, knee 0, ankle -12.5): hip %s knee %s ankle %s" % (sag(hip), sag(knee), sag(ank)))
for val in (10.0, -10.0):
    d = pose(**{**base, "knee_L": val})
    a = d.xanchor[J("ankle_L")] - d.xanchor[J("knee_L")]
    print("knee reading %+5.1f: ankle relative to knee %s  -> %s" % (val, sag(a), "FLEXION (ankle back)" if a[0] < 0 else "extension (ankle forward)"))
for val in (10.0, -10.0):
    d = pose(**{**base, "hip_L": val})
    k = d.xanchor[J("knee_L")] - d.xanchor[J("hip_L")]
    print("hip reading %+5.1f: knee relative to hip %s -> %s" % (val, sag(k), "FLEXION (knee forward)" if k[0] > 0 else "extension (knee back)"))
for val in (-20.0, -12.5, -5.0, 0.0):
    d = pose(**{**base, "ankle_L": val})
    ex = d.geom_xmat[G("foot_L_contact")].reshape(3, 3)[:, 0]
    shank = d.xanchor[J("ankle_L")] - d.xanchor[J("knee_L")]
    shank_pitch = np.degrees(np.arctan2(-shank[0], -shank[2]))      # angle of the shank from vertical, positive = ankle forward of knee
    sole_pitch = np.degrees(np.arctan2(ex[2], ex[0]))               # toe up positive
    print("ankle reading %+6.1f: sole pitch %+.2f deg (toe up +), shank pitch %+.2f deg -> sole relative to shank-perpendicular %+.2f deg" % (
        val, sole_pitch, shank_pitch, sole_pitch - shank_pitch))
    t = d.xanchor[J("toe_L")] - d.xanchor[J("ankle_L")]
    print("               toe joint relative to ankle %s" % sag(t))
