r"""No joint, no hinge sign to reason about: a free ball tied to a fixed point by one tendon, one motor. Read only.
    D:\Anaconda\envs\myo\python.exe -I ball_tendon.py
"""
import sys

import mujoco

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
OBJ = mujoco.mjtObj
print("mujoco", mujoco.__version__)
for gear in (1.0, -1.0):
    XML = """
<mujoco>
  <option gravity="0 0 0"/>
  <worldbody>
    <body name="ball" pos="0 0 1">
      <freejoint/>
      <geom type="sphere" size="0.05" mass="1"/>
      <site name="onball" pos="0 0 0"/>
    </body>
    <site name="anchor" pos="0.3 0 1"/>
  </worldbody>
  <tendon>
    <spatial name="t" width="0.005"><site site="anchor"/><site site="onball"/></spatial>
  </tendon>
  <actuator><motor name="mot" tendon="t" gear="%g"/></actuator>
</mujoco>
""" % gear
    m = mujoco.MjModel.from_xml_string(XML)
    d = mujoco.MjData(m)
    a = mujoco.mj_name2id(m, OBJ.mjOBJ_ACTUATOR, "mot")
    d.ctrl[a] = 5.0
    mujoco.mj_forward(m, d)
    print("gear %+.0f, command +5 N: actuator_force %+.2f, generalized force on the ball's x %+.4f" % (
        gear, d.actuator_force[0], d.qfrc_actuator[0]))
    x0, l0 = float(d.qpos[0]), float(d.ten_length[0])
    for _ in range(25):
        mujoco.mj_step(m, d)
    print("           after 25 steps: ball x %+.4f -> %+.4f (anchor at x = +0.3); tendon %.4f -> %.4f m (%s)" % (
        x0, float(d.qpos[0]), l0, float(d.ten_length[0]), "the ball moved TOWARD the anchor: a pull" if d.qpos[0] > x0 else "the ball moved AWAY from the anchor: a push"))
