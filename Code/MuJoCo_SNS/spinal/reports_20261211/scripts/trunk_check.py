import sys
import numpy as np
import mujoco
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
mj = mujoco.MjModel.from_xml_path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml")
Q = {n: int(mj.joint(n).qposadr[0]) for n in ("pelvis_tilt", "pelvis_list", "pelvis_rotation", "lumbar_extension", "lumbar_bending", "lumbar_rotation", "hip_flexion_r", "hip_flexion_l", "knee_angle_r", "pelvis_ty")}
for name in sys.argv[1:]:
    a = np.load(r"D:/temp/queue_20261211/combo/runs/%s/config.aligned.npz" % name, allow_pickle=False)
    t, qp = a["t"], a["qpos"]
    print(name)
    for k in (0, len(t) // 6, len(t) // 3, len(t) // 2, 2 * len(t) // 3, 5 * len(t) // 6, len(t) - 1):
        d = np.degrees(qp[k, [Q[n] for n in ("pelvis_tilt", "pelvis_list", "pelvis_rotation", "lumbar_extension", "lumbar_bending", "lumbar_rotation", "hip_flexion_r", "hip_flexion_l", "knee_angle_r")]])
        print("  t %.1f  tilt %6.1f list %6.1f rotation %6.1f | lumbar ext %6.1f bend %6.1f rot %6.1f | hip r %6.1f l %6.1f knee r %6.1f | pelvis height %.3f" % (t[k], *d, qp[k, Q["pelvis_ty"]]))
