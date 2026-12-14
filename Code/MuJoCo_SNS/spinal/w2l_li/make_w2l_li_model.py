r"""Corrected W2L model: Li's walker with Li's own muscle settings and AnimatLab's muscle equation in the loop.

Builds `w2l_li.xml` and `w2l_li_muscles.json` from Li's project file
(Neuromechanical_Models\Li Model\walk tester rearranged.aproj), read only. The parser of the existing port
(w2l_mujoco\make_w2l_mjcf.py) is imported; nothing of the port is written.

Conversion. Only the root pose is converted to the MuJoCo frame, MuJoCo(x,y,z) = AnimatLab(x,-z,y): position A p and
rotation A R. Every local quantity stays exactly as in the file: body positions and rotations relative to the parent,
joint positions and axes, attachment points, centers of mass, and box sizes. A box in AnimatLab has Length along x,
Height along y, and Width along z of its own body frame (VortexAnimatSim VsBox.cpp: new VxBox(Length, Height, Width);
source read 2026-12-13).

Why the port (spinal\w2l_mujoco\w2l_ground.xml) is not Li's body:
  1. It composed each body's relative rotation as R_parent^T R_child, but a LocalMatrix of a child is already relative
     to its parent. The foot, toe, and contact pads therefore sit rotated about their fore-aft axis: in the port the
     ankle is 3.3 cm out of the leg plane and 10 cm behind the knee; in Li's file it is in the plane, under the knee.
  2. It wrote the box sizes in the order (Length, Height, Width) into relabeled local coordinates, which turned the
     thigh and shin into 42 cm bars along the hinge axis, stood the toe pad on edge, and made the trunk 27.8 cm tall
     instead of 27.8 cm wide.
  3. Its root pose differs from Li's file (0.993 m and 6.4 degrees of pitch against 1.020 m and 10.5 degrees).
  4. Its joint readings are not Li's angles. AnimatLab reports a hinge angle with the opposite sense to MuJoCo's for
     the same axis vector. The port corrected that for the knee only (range written as -60 to 0), so in the port the
     hip has 12 degrees of flexion and 26 of extension and the ankle only turns toes-up. Li's limits, in his own angles:
     knee 0 to 60 in flexion, hip -15 in extension to 23 in flexion, ankle -20 to -5. An ankle reading of -12.5 puts
     the foot at a right angle to the shank, so with a level foot the shank can lean 7.5 degrees back to 7.5 forward.
     His recorded traces agree (knee 0 to 50, ankle 0 to -20, hip held at +23 in swing).
Three facts from Li's own recording agree with this conversion and not with the port: his height column starts at
1.020 m; his legs are planar; at his default pose the ankle and knee muscles are within 1 mm of their resting lengths.

Muscles: one MuJoCo spatial tendon and one motor per muscle, no joint-damping stand-in. animatlab_muscle.py computes
the tension with AnimatLab's equation at every physics step and writes it to the motor.

Sign of a muscle motor (found 2026-12-13; until then every muscle pushed). In MuJoCo 2.3.7 a positive force on a
tendon makes it longer: a motor with gear 1 and command T drives each joint toward the side that stretches the tendon,
and the tendon lengthens while the force acts. MuJoCo's own muscle element reports a negative force for that reason
(ball_tendon.py, rod_muscle.py). A tension has to shorten the tendon, so the gear here is -1, as in the AnimatLab
importer of virtual_walker_20261031\import_virtual_walker.py. The static analysis never used the motors: it forms a
muscle's torque as minus the length derivative times the tension, which is the pull. The standing tests run before
the fix (every muscle at its ceiling, and the postural pattern) are void.

Toe springs: Li's springs (natural length, stiffness 16000 N/m, damping 20000 N s/m) as MuJoCo tendon springs. The
damping is Li's own; the earlier port capped it at 172 N s/m. With that damping on a 64 g toe, MuJoCo's default Euler
integrator, which treats tendon damping explicitly, diverged within 5 ms of the standing test (thousands of newtons in
one step). The model therefore uses the integrator "implicitfast", which treats passive damping implicitly; the same
2 s then stay bounded (dbg_stand.py). Muscle forces enter through the motor controls and are unchanged by this.

Joint limits. In Li's file the limits are stiff springs with no damping and no restitution (hip 1e9, knee and ankle
5e6 N m/rad), so a joint of his model cannot pass its limit by more than 0.01 degree. MuJoCo has no rigid limits at a
1 ms step, and with its default settings the ankle of this model gave way by 22 degrees under a steady 40 N m and by
80 degrees under full muscle action in air (knee 84, hip 37; toe_limit_test.py). The limit time constant is therefore
set to 2 ms, the smallest that is stable at the step. Measured (limit_give.py): the limits then give way by 0.05 degree
or less under a steady 80 N m, by up to 0.9 degree when a joint arrives at 15 rad/s, and by up to 7 degree at 100 rad/s.
With every muscle at its ceiling in air the knee and ankle arrive at about 100 rad/s and pass their limits by 6.6 and
7.6 degree.

Controller label -> Li's muscle, by function:
  Hip ext -> hip_*_stance (back path)      Hip flx -> hip_*_swing (front path)
  knee extension -> knee_*_stance          knee flexion -> knee_*_swing
  ankle plantarflexion -> ankle_*_stance (back path)   ankle dorsiflexion -> ankle_*_swing (front path)

Run:
    D:\Anaconda\envs\myo\python.exe -I make_w2l_li_model.py
"""
from __future__ import annotations

import io
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PORT = os.path.normpath(os.path.join(HERE, "..", "w2l_mujoco"))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))
sys.path.insert(0, PORT)
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

import make_w2l_mjcf as G  # noqa: E402  (read-only parser)
import mujoco  # noqa: E402

LI_APROJ = os.path.join(REPO, "Neuromechanical_Models", "Li Model", "walk tester rearranged.aproj")
XML_OUT = os.path.join(HERE, "w2l_li.xml")
JSON_OUT = os.path.join(HERE, "w2l_li_muscles.json")
LIMIT_SOLREF = "0.002 1"                   # joint limit: time constant 2 ms (smallest stable at the 1 ms step), damping ratio 1
LIMIT_SOLIMP = "0.95 0.999 0.001 0.5 2"   # joint limit impedance: d_min, d_max, width, midpoint, power
MUSCLE_GEAR = -1                        # a positive force on a tendon makes it longer in MuJoCo; a tension shortens it
A = np.array(G._A, float)               # AnimatLab (x,y,z) -> MuJoCo (x,-z,y)

LABEL_MAP = {
    "L Hip ext": "hip_L_stance", "L Hip flx": "hip_L_swing",
    "R Hip ext": "hip_R_stance", "R Hip flx": "hip_R_swing",
    "L_knee extension": "knee_L_stance", "L_knee flexion": "knee_L_swing",
    "R_knee extension": "knee_R_stance", "R_knee flexion": "knee_R_swing",
    "L_ankle plantarflexion": "ankle_L_stance", "L_ankle dorsiflexion": "ankle_L_swing",
    "R_ankle plantarflexion": "ankle_R_stance", "R_ankle dorsiflexion": "ankle_R_swing",
}


def quat(R):
    return G.norm_quat(G.quat_from_mat([[float(x) for x in row] for row in np.asarray(R)]))


def build(m):
    lines = []
    L = lines.append
    L('<mujoco model="w2l_li_animatlab_muscles">')
    L('  <!-- Made by make_w2l_li_model.py from Li\'s project file (read only).')
    L('       Only the root pose is converted, MuJoCo(x,y,z) = AnimatLab(x,-z,y); every local coordinate, frame,')
    L('       joint, attachment, and box size (Length x, Height y, Width z) is as in the file.')
    L('       One motor per muscle with gear %d: in MuJoCo a positive force on a tendon makes it longer, a tension has to' % MUSCLE_GEAR)
    L('       shorten it. The tension comes from animatlab_muscle.py at every physics step.')
    L('       Joint limits: time constant %s (Li\'s limits are rigid; MuJoCo\'s defaults gave way by tens of degrees).'
      % LIMIT_SOLREF.replace(" ", ", damping ratio "))
    L('       Toe springs carry Li\'s own damping (no cap); the integrator is implicitfast so that this damping is stable. -->')
    L('  <compiler angle="radian" autolimits="true"/>')
    L('  <option timestep="%g" gravity="0 0 %g" integrator="implicitfast"/>' % (m["timestep"], m["gravity"]))
    L('  <default>')
    L('    <joint type="hinge" damping="0"/>')
    L('    <geom type="box" density="0" contype="1" conaffinity="1"/>')
    L('    <site type="sphere" size="0.006" group="3"/>')
    L('  </default>')
    L('  <worldbody>')
    L('    <geom name="ground" type="plane" size="5 5 0.1" pos="0 0 0"')
    L('          friction="1 0.005 0.0001" contype="1" conaffinity="1"/>')

    def emit(b, indent):
        if b.type in ("LinearHillMuscle", "LinearHillStretchReceptor", "Spring", "Attachment"):
            return
        pad = "  " * indent
        if b.parent is None:                                 # root: world pose, converted
            pos, R = A @ np.array(b.p_world), A @ np.array(b.R_world)
        else:                                                # child: exactly as in the file
            pos, R = np.array(b.pos_al), np.array(b.R_al)
        name = G.mj_name("body", b.name)
        L('%s<body name="%s" pos="%s" quat="%s">' % (pad, name, G.f3(pos.tolist()), G.f3(quat(R))))
        if b.parent is None:
            L('%s  <freejoint name="root"/>' % pad)
        if b.type == "Box" and b.mass_kg > 0:
            length, width, height = b.lwh
            d = (length, height, width)                      # full size along the body's x, y, z
            mass = b.mass_kg
            I = [mass / 12.0 * (d[1] ** 2 + d[2] ** 2), mass / 12.0 * (d[0] ** 2 + d[2] ** 2), mass / 12.0 * (d[0] ** 2 + d[1] ** 2)]
            L('%s  <inertial pos="%s" mass="%g" diaginertia="%s"/>' % (pad, G.f3(b.com), mass, G.f3(I)))
            if b.joint is not None:
                j = b.joint
                # The hinge turns about the joint's local x axis. AnimatLab reports the angle with the opposite sense to
                # MuJoCo's for the same axis vector (its limit flap is drawn at minus the limit angle, VsHingeLimit.cpp,
                # and Li's knee reads 0 to 60 in flexion). The axis is therefore reversed, so that a reading here is
                # Li's angle: knee 0 to 60 in flexion, hip -15 in extension to 23 in flexion, ankle -20 to -5
                # (-12.5 puts the foot at a right angle to the shank).
                axis = -(np.array(j["R_local_al"]) @ np.array([1.0, 0.0, 0.0]))
                jattrs = 'name="%s" pos="%s" axis="%s"' % (G.mj_name("joint", j["name"]), G.f3(j["pos_local_al"]), G.f3(axis.tolist()))
                if j["enable_limits"] and j["lower_deg"] is not None and j["upper_deg"] is not None:
                    lo, hi = j["lower_deg"] * G.D2R, j["upper_deg"] * G.D2R
                    jattrs += (' limited="false"' if abs(lo) < 1e-12 and abs(hi) < 1e-12
                               else ' limited="true" range="%.10g %.10g" solreflimit="%s" solimplimit="%s"' % (lo, hi, LIMIT_SOLREF, LIMIT_SOLIMP))
                else:
                    jattrs += ' limited="false"'
                L("%s  <joint %s/>" % (pad, jattrs))
            L('%s  <geom name="%s" size="%s" friction="1 0.005 0.0001" rgba="0.7 0.7 0.7 1"/>'
              % (pad, G.mj_name("geom", b.name), G.f3([x / 2.0 for x in d])))
        for att in m["bodies"]:
            if att.type == "Attachment" and att.parent is b:
                att.site_name = G.mj_name("site", att.name, prefix="site_")
                L('%s  <site name="%s" pos="%s"/>' % (pad, att.site_name, G.f3(att.pos_al)))
        for c in b.children:
            emit(c, indent + 1)
        L("%s</body>" % pad)

    emit(m["root"], 2)
    L('  </worldbody>')
    L('  <tendon>')
    for mus in m["muscles"]:
        sites = [m["by_id"][aid].site_name for aid in mus["attach_ids"]]
        L('    <spatial name="t_%s">%s</spatial>' % (mus["name"], "".join('<site site="%s"/>' % s for s in sites)))
    for spr in m["springs"]:
        sites = [m["by_id"][aid].site_name for aid in spr["attach_ids"]]
        L('    <spatial name="t_%s" stiffness="%g" damping="%g" springlength="%g">%s</spatial>'
          % (spr["name"], spr["stiffness"], spr["damping"], spr["natural_length"], "".join('<site site="%s"/>' % s for s in sites)))
    L('  </tendon>')
    L('  <actuator>')
    for mus in m["muscles"]:
        L('    <motor name="%s" tendon="t_%s" gear="%d"/>' % (mus["name"], mus["name"], MUSCLE_GEAR))
    L('  </actuator>')
    L('</mujoco>')
    return "\n".join(lines) + "\n"


def muscle_table(m):
    """Per muscle: AnimatLab settings and the controller label that drives it."""
    out = []
    for i, mus in enumerate(m["muscles"]):
        labels = [k for k, v in LABEL_MAP.items() if v == mus["name"]]
        assert len(labels) == 1, ("muscle without one controller label", mus["name"], labels)
        atts = [m["by_id"][aid] for aid in mus["attach_ids"]]
        out.append({
            "name": mus["name"], "actuator": i, "tendon": "t_" + mus["name"], "label": labels[0],
            "attachments": [a.name for a in atts], "parents": [a.parent.name for a in atts],
            "Kse": mus["kse"], "Kpe": mus["kpe"], "B": mus["B"],
            "L0": mus["resting_length"], "Lwidth": mus["lwidth"], "PeLength": mus["pe_length"],
            "Tmax": mus["max_tension"],
            "sigmoid_a": mus["st_a"], "sigmoid_b": mus["st_b"], "sigmoid_c": mus["st_c"], "sigmoid_d": mus["st_d"],
        })
    return out


def main():
    G._used.clear()
    m = G.parse_aproj(LI_APROJ)
    xml = build(m)
    xml = G.add_spawn_keyframe(xml)
    with open(XML_OUT, "w", encoding="utf-8") as f:
        f.write(xml)
    with open(JSON_OUT, "w", encoding="utf-8") as f:
        json.dump({"source": LI_APROJ, "timestep": m["timestep"], "gravity": m["gravity"],
                   "label_map": LABEL_MAP, "muscles": muscle_table(m),
                   "joint_limit_solref": LIMIT_SOLREF, "joint_limit_solimp": LIMIT_SOLIMP, "actuator_gear": MUSCLE_GEAR,
                   "springs": [{"name": s["name"], "stiffness": s["stiffness"], "natural_length": s["natural_length"],
                                "damping": s["damping"]}
                               for s in m["springs"]]}, f, indent=1)
    model = mujoco.MjModel.from_xml_path(XML_OUT)
    print("wrote", XML_OUT)
    print("wrote", JSON_OUT)
    print("bodies %d, joints %d, geoms %d, sites %d, tendons %d, actuators %d, timestep %g s, mass %.3f kg" % (
        model.nbody, model.njnt, model.ngeom, model.nsite, model.ntendon, model.nu, model.opt.timestep, model.body_mass.sum()))


if __name__ == "__main__":
    main()
