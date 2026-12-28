"""Scratch experiment: three conversions of Li's body side by side, judged on world geometry at Li's default pose.

  port      : the existing w2l_ground.xml (relabeled local coordinates, relative rotations composed R_parent^T R_child)
  relabel   : local coordinates relabeled by A, boxes (L, H, W) along AnimatLab (x, y, z), frames as the port makes them
  verbatim  : only the root pose is converted; every local position, frame, box size, and joint stays as in the file

    D:\\Anaconda\\envs\\myo\\python.exe -I convert_variants.py <out xml> <port xml>
"""
import os
import sys
import xml.etree.ElementTree as ET

import mujoco
import numpy as np

np.set_printoptions(precision=3, suppress=True)
sys.path.insert(0, r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\w2l_mujoco")
import make_w2l_mjcf as G  # noqa: E402

LI = r"D:\GitHub\Bipedal_Robot\Neuromechanical_Models\Li Model\walk tester rearranged.aproj"
A = np.array(G._A, float)
skip = ("LinearHillMuscle", "LinearHillStretchReceptor", "Spring", "Attachment")


def quat(R):
    return G.norm_quat(G.quat_from_mat([[float(x) for x in row] for row in np.asarray(R)]))


def build_verbatim(m):
    out = ['<mujoco model="verbatim">', '  <compiler angle="radian" autolimits="true"/>',
           '  <option timestep="%g" gravity="0 0 %g"/>' % (m["timestep"], m["gravity"]),
           '  <default><joint type="hinge" damping="0"/><geom type="box" density="0" contype="1" conaffinity="1"/>'
           '<site type="sphere" size="0.006" group="3"/></default>', '  <worldbody>',
           '    <geom name="ground" type="plane" size="5 5 0.1" pos="0 0 0" friction="1 0.005 0.0001"/>']

    def emit(b, indent):
        if b.type in skip:
            return
        pad = "  " * indent
        if b.parent is None:
            p, R = A @ np.array(b.p_world), A @ np.array(b.R_world)       # local coordinates stay: world rotation is A R
        else:
            p, R = np.array(b.pos_al), np.array(b.R_al)
        name = G.mj_name("body", b.name)
        out.append('%s<body name="%s" pos="%s" quat="%s">' % (pad, name, G.f3(p.tolist()), G.f3(quat(R))))
        if b.parent is None:
            out.append('%s  <freejoint name="root"/>' % pad)
        if b.type == "Box" and b.mass_kg > 0:
            L, W, H = b.lwh                                       # AnimatLab: Length x, Height y, Width z
            d = (L, H, W)
            mass = b.mass_kg
            I = [mass / 12.0 * (d[1] ** 2 + d[2] ** 2), mass / 12.0 * (d[0] ** 2 + d[2] ** 2), mass / 12.0 * (d[0] ** 2 + d[1] ** 2)]
            out.append('%s  <inertial pos="%s" mass="%g" diaginertia="%s"/>' % (pad, G.f3(b.com), mass, G.f3(I)))
            if b.joint is not None:
                j = b.joint
                ax = np.array(j["R_local_al"]) @ np.array([1.0, 0.0, 0.0])      # joint local x, in body coordinates
                ja = 'name="%s" pos="%s" axis="%s"' % (G.mj_name("joint", j["name"]), G.f3(j["pos_local_al"]), G.f3(ax.tolist()))
                if j["enable_limits"] and j["lower_deg"] is not None:
                    lo, hi = j["lower_deg"] * G.D2R, j["upper_deg"] * G.D2R
                    ja += (' limited="false"' if abs(lo) < 1e-12 and abs(hi) < 1e-12 else ' limited="true" range="%.10g %.10g"' % (lo, hi))
                else:
                    ja += ' limited="false"'
                out.append("%s  <joint %s/>" % (pad, ja))
            out.append('%s  <geom name="%s" size="%s" friction="1 0.005 0.0001"/>' % (pad, G.mj_name("geom", b.name), G.f3([x / 2 for x in d])))
        for att in m["bodies"]:
            if att.type == "Attachment" and att.parent is b:
                att.site_name = G.mj_name("site", att.name, prefix="site_")
                out.append('%s  <site name="%s" pos="%s"/>' % (pad, att.site_name, G.f3(att.pos_al)))
        for c in b.children:
            emit(c, indent + 1)
        out.append("%s</body>" % pad)

    emit(m["root"], 2)
    out.append("  </worldbody>")
    out.append("  <tendon>")
    for mus in m["muscles"]:
        out.append('    <spatial name="t_%s">%s</spatial>' % (mus["name"], "".join('<site site="%s"/>' % m["by_id"][a].site_name for a in mus["attach_ids"])))
    for s in m["springs"]:
        out.append('    <spatial name="t_%s" stiffness="%g" damping="172" springlength="%g">%s</spatial>' % (
            s["name"], s["stiffness"], s["natural_length"], "".join('<site site="%s"/>' % m["by_id"][a].site_name for a in s["attach_ids"])))
    out.append("  </tendon>")
    out.append("  <actuator>")
    for mus in m["muscles"]:
        out.append('    <motor name="%s" tendon="t_%s" gear="1"/>' % (mus["name"], mus["name"]))
    out.append("  </actuator>")
    out.append("</mujoco>")
    return "\n".join(out) + "\n"


def report(path, label):
    m = mujoco.MjModel.from_xml_path(path)
    d = mujoco.MjData(m)
    mujoco.mj_forward(m, d)                                   # default pose qpos0
    J = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_JOINT, n)
    Gid = lambda n: mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_GEOM, n)
    print("== %s: total mass %.3f kg, ground contact at qpos0: %d pairs" % (label, m.body_mass.sum(), d.ncon))
    for n in ("Root", "femur_L", "tibia_L", "foot_L", "toe_L", "foot_L_contact", "toe_L_contact"):
        g = Gid(n)
        R = d.geom_xmat[g].reshape(3, 3)
        h = m.geom_size[g]
        ext = 2 * (np.abs(R) @ h)
        print("  %-14s center %s  world extent x %.3f y %.3f z %.3f" % (n, np.round(d.geom_xpos[g], 3).tolist(), ext[0], ext[1], ext[2]))
    hip, knee = d.xanchor[J("hip_L")], d.xanchor[J("knee_L")]
    ank, toe = d.xanchor[J("ankle_L")], d.xanchor[J("toe_L")]
    fc, tc = d.geom_xpos[Gid("foot_L")], d.geom_xpos[Gid("foot_L_contact")]
    print("  hip %s knee %s ankle %s toe %s" % (np.round(hip, 3).tolist(), np.round(knee, 3).tolist(), np.round(ank, 3).tolist(), np.round(toe, 3).tolist()))
    print("  thigh %.4f m, shank %.4f m; ankle minus foot-box center %s; ankle minus sole-pad center %s" % (
        np.linalg.norm(hip - knee), np.linalg.norm(knee - ank), np.round(ank - fc, 3).tolist(), np.round(ank - tc, 3).tolist()))
    for jn in ("hip_L", "knee_L", "ankle_L", "toe_L"):
        j = J(jn)
        print("  axis %-8s world %s" % (jn, np.round(d.xaxis[j], 3).tolist()))
    # sole corners relative to the ankle in world x and z, and the hip line
    g = Gid("foot_L_contact")
    R = d.geom_xmat[g].reshape(3, 3)
    h = m.geom_size[g]
    cs = np.array([d.geom_xpos[g] + R @ (h * np.array(s)) for s in [(a, b, c) for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)]])
    print("  sole pad corners: x %.3f to %.3f, y %.3f to %.3f, z %.4f to %.4f; root z %.3f" % (
        cs[:, 0].min(), cs[:, 0].max(), cs[:, 1].min(), cs[:, 1].max(), cs[:, 2].min(), cs[:, 2].max(), d.qpos[2]))


if __name__ == "__main__":
    G._used.clear()
    m = G.parse_aproj(LI)
    xml = build_verbatim(m)
    open(sys.argv[1], "w", encoding="utf-8").write(xml)
    G._used.clear()
    report(sys.argv[2], "port (existing file)")
    report(sys.argv[1], "verbatim (only the root pose converted)")
