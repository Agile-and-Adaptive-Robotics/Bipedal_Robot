"""Time courses of the trunk joint, the trunk muscle drive, the trunk pattern cells, and the rhythm cells.

    D:\\Anaconda\\envs\\myo\\python.exe trunk_drive.py <trial name> [trial name ...]

Prints means over 0.4 s windows from 0.4 s to 3.8 s, then every second: lumbar angle and pelvis tilt (deg, negative
lumbar = bent forward), trunk motor-cell voltages (mV), selected leg motor cells, and the recorded nerve cells.
"""
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
mj = mujoco.MjModel.from_xml_path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml")
Q = {n: int(mj.joint(n).qposadr[0]) for n in ("pelvis_tilt", "lumbar_extension", "hip_flexion_r", "knee_angle_r")}
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
SHOW = ("MN_ercspn_r", "MN_ercspn_l", "MN_intobl_r", "MN_intobl_l", "MN_extobl_r", "MN_extobl_l", "MN_psoas_r", "MN_iliacus_r", "MN_glut_max1_r", "MN_rect_fem_r",
        "MN_vas_int_r", "MN_bifemsh_r", "MN_soleus_r", "MN_tib_ant_r")
for name in sys.argv[1:]:
    a = np.load(str(HERE / name / "config.npz"), allow_pickle=False)
    b = np.load(str(HERE / name / "config.aligned.npz"), allow_pickle=False)
    t, ctrl, acts, nn = a["t"], a["ctrl"], ["MN_" + mj.actuator(i).name for i in range(mj.nu)], [str(x) for x in a["neuro_names"]]
    tb, qp = b["t"], b["qpos"]
    print(f"\n{name}: nerve record {len(t)} samples at {1e3 * (t[1] - t[0]):.0f} ms, body record {len(tb)} samples at {1e3 * (tb[1] - tb[0]):.0f} ms; ctrl {ctrl.shape[1]} columns")
    lum = np.degrees(qp[:, Q["lumbar_extension"]])
    tilt = np.degrees(qp[:, Q["pelvis_tilt"]])
    hip = np.degrees(qp[:, Q["hip_flexion_r"]])
    knee = np.degrees(qp[:, Q["knee_angle_r"]])
    edges = [0, .6, 1., 1.4, 1.8, 2.2, 2.6, 3., 3.4, 3.8, 4.8, 5.8, 6.8, 7.8]
    print("window s     " + " ".join(f"{x[3:]:>8s}" for x in SHOW))
    for t0, t1 in zip(edges[:-1], edges[1:]):
        m = slice(int(np.argmax(t >= t0)), int(np.argmax(t >= t1)))
        mb = slice(int(np.argmax(tb >= t0)), int(np.argmax(tb >= t1)))
        print(f"{t0:4.1f}-{t1:4.1f} lum {np.mean(lum[mb]):7.1f} tilt {np.mean(tilt[mb]):6.1f} hip {np.mean(hip[mb]):6.1f} knee {np.mean(knee[mb]):6.1f} | "
              + " ".join(f"{np.mean(ctrl[m, acts.index(x)]):8.2f}" for x in SHOW if x in acts))
    print("nerve cells: " + " ".join(f"{x}={np.mean(a['neuro'][:, j]):.1f}/{np.max(a['neuro'][:, j]):.1f}" for j, x in enumerate(nn)))
