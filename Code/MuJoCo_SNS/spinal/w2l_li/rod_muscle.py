r"""Does MuJoCo's own muscle element pull or push in this engine build? A rod on a hinge, tied to a fixed point. Read only.
A positive joint angle swings the rod's tip AWAY from the anchor, so a pull turns the joint negative.
    D:\Anaconda\envs\myo\python.exe -I rod_muscle.py
"""
import sys

import mujoco

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
OBJ = mujoco.mjtObj
print("mujoco", mujoco.__version__)
XML = """
<mujoco>
  <option gravity="0 0 0"/>
  <worldbody>
    <body name="rod" pos="0 0 1">
      <joint name="hinge" type="hinge" axis="0 1 0" range="-0.4 0.4" limited="true"/>
      <geom type="capsule" fromto="0 0 0 0 0 -0.5" size="0.02" mass="1"/>
      <site name="tip" pos="0 0 -0.5"/>
    </body>
    <site name="anchor" pos="0.3 0 1"/>
  </worldbody>
  <tendon>
    <spatial name="t" width="0.005"><site site="anchor"/><site site="tip"/></spatial>
  </tendon>
  <actuator>
    <muscle name="mus" tendon="t" force="10"/>
    <motor name="mot" tendon="t" gear="1"/>
  </actuator>
</mujoco>
"""
m = mujoco.MjModel.from_xml_string(XML)
print("muscle: gear %s gainprm[0:2] %s biasprm[0:3] %s; motor: gear %s" % (
    m.actuator_gear[0][:2].tolist(), m.actuator_gainprm[0][:2].tolist(), m.actuator_biasprm[0][:3].tolist(), m.actuator_gear[1][:2].tolist()))
for label, a, act, steps in (("muscle", 0, 1.0, 200), ("motor", 1, 5.0, 50)):
    d = mujoco.MjData(m)
    d.ctrl[a] = act
    mujoco.mj_forward(m, d)
    q0, l0 = float(d.qpos[0]), float(d.ten_length[0])
    f0 = float(d.actuator_force[a])
    for _ in range(steps):
        mujoco.mj_step(m, d)
    print("%-6s command %g held for %d steps of %g ms: force at the start %+.2f, at the end %+.2f; joint angle %+.4f -> %+.4f rad (%s); tendon %.4f -> %.4f m (%s)" % (
        label, act, steps, 1000 * m.opt.timestep, f0, float(d.actuator_force[a]), q0, float(d.qpos[0]),
        "tip swung TOWARD the anchor" if d.qpos[0] < q0 else "tip swung AWAY from the anchor", l0, float(d.ten_length[0]),
        "shortened: a pull" if d.ten_length[0] < l0 else "lengthened: a push"))
