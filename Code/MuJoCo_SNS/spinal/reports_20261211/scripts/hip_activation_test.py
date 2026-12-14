"""Real-activation test of the hip muscles on the repaired human model: which way does each muscle move its joint?

    D:\\Anaconda\\envs\\myo\\python.exe hip_activation_test.py

Builds the model the way audit_signs.py does (runner repairs and harness), lifts it off the ground, and activates one
muscle at a time for 0.3 s from the keyframe pose. Prints the change of the joint angle in degrees (hip positive =
flexion and adduction after the runner's hip-frame fix; knee negative = flexion).
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal")
import mujoco  # noqa: E402
import numpy as np  # noqa: E402
import runner as R  # noqa: E402

model = mujoco.MjModel.from_xml_path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml")
data = mujoco.MjData(model)
mujoco.mj_resetDataKeyframe(model, data, 0)
key_pose = R.capture_pose(model)
model = R.apply_harness(model, data)
print("runner hip frame (1 = the file's positive angle is already flexion or adduction):", R.HIP_FRAME)
# move the floor down so that nothing touches it
floor = mujoco.mj_name2id(model, mujoco.mjtObj.mjOBJ_GEOM, "floor")
if floor >= 0:
    model.geom_pos[floor][2] -= 5.0 if model.geom_pos[floor].ndim else 0.
cases = [("glut_max2_r", "hip_flexion_r"), ("iliacus_r", "hip_flexion_r"), ("psoas_r", "hip_flexion_r"), ("sar_r", "hip_flexion_r"),
         ("add_long_r", "hip_adduction_r"), ("glut_med1_r", "hip_adduction_r"), ("vas_lat_r", "knee_angle_r"), ("bifemsh_r", "knee_angle_r")]
for muscle, joint in cases:
    d = mujoco.MjData(model)
    R.seed_pose(model, d, key_pose)
    mujoco.mj_forward(model, d)
    adr = int(model.joint(joint).qposadr[0])
    q0 = float(d.qpos[adr])
    aid = mujoco.mj_name2id(model, mujoco.mjtObj.mjOBJ_ACTUATOR, muscle)
    d.ctrl[:] = 0.
    d.ctrl[aid] = 1.
    for _ in range(150):
        mujoco.mj_step(model, d)
    print(f"{muscle:12s} alone: {joint:16s} moves {np.rad2deg(float(d.qpos[adr]) - q0):7.2f} deg in 0.3 s")
