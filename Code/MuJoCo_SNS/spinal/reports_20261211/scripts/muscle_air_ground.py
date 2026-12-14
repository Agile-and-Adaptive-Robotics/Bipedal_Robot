"""Muscle activation, air against ground, for the right leg.

    D:\\Anaconda\\python.exe muscle_air_ground.py <air trial> <ground trial> [muscle ...]

Per muscle: mean and largest recorded activation in each trial, and the right leg's hip and knee angles at the instants
of the leg's largest knee flexion.
"""
import sys
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
air, ground = sys.argv[1], sys.argv[2]
SHOW = sys.argv[3:] or ["bifemsh_r", "bifemlh_r", "semimem_r", "med_gas_r", "lat_gas_r", "vas_int_r", "vas_lat_r", "rect_fem_r", "iliacus_r", "psoas_r", "tfl_r",
                        "sar_r", "glut_max1_r", "glut_max3_r", "soleus_r", "tib_ant_r", "ercspn_r", "add_long_r", "grac_r"]
rec = {}
for label, name in (("air", air), ("ground", ground)):
    a = np.load(str(HERE / name / "config.aligned.npz"), allow_pickle=False)
    m = None
    import mujoco
    mm = mujoco.MjModel.from_binary_path(str(HERE / name / "model.mjb"))
    names = [mujoco.mj_id2name(mm, mujoco.mjtObj.mjOBJ_ACTUATOR, i) for i in range(mm.nu)]
    rec[label] = (a, names, mm)
print(f"{'muscle':11s} | {'air mean':>8s} {'air max':>8s} | {'ground mean':>11s} {'ground max':>10s}")
for s in SHOW:
    row = []
    for label in ("air", "ground"):
        a, names, mm = rec[label]
        i = names.index(s)
        t = a["t"]
        k = t >= 4.0
        row += [float(a["act"][k, i].mean()), float(a["act"][k, i].max())]
    print(f"{s:11s} | {row[0]:8.3f} {row[1]:8.3f} | {row[2]:11.3f} {row[3]:10.3f}")
for label in ("air", "ground"):
    a, names, mm = rec[label]
    jn = {n: int(mm.joint(n).qposadr[0]) for n in ("hip_flexion_r", "knee_angle_r", "ankle_angle_r", "pelvis_ty", "pelvis_tilt")}
    q = a["qpos"]
    k = a["t"] >= 4.0
    knee = np.degrees(q[k, jn["knee_angle_r"]])
    hip = np.degrees(q[k, jn["hip_flexion_r"]])
    i = int(np.argmin(knee))
    print(f"{label}: after 4 s  hip {hip.min():6.1f} to {hip.max():6.1f} (most flexed at {np.mean(a['t'][k][np.argmax(hip)]):.2f} s), knee {knee.min():6.1f} to {knee.max():6.1f} (most bent at {np.mean(a['t'][k][i]):.2f} s, hip then {hip[i]:6.1f}), "
          f"ankle {np.degrees(q[k, jn['ankle_angle_r']]).min():6.1f} to {np.degrees(q[k, jn['ankle_angle_r']]).max():6.1f}, pelvis height {q[k, jn['pelvis_ty']].min():.3f} to {q[k, jn['pelvis_ty']].max():.3f}, tilt {np.degrees(q[k, jn['pelvis_tilt']]).mean():5.1f}")
