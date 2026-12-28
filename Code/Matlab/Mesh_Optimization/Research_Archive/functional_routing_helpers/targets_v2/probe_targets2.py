"""Probe OpenSim 4.4.1 API facts needed for the signed per-pose target build.

Checks (all printed, no side effects on repo files):
 1. Muscle census of gait2392_simbody.osim: total count, concrete classes, and
    presence of every target_contract.json stockMuscles entry.
 2. Sign convention of Muscle::computeMomentArm: compare against a central
    finite difference of muscle.getLength(state) wrt the coordinate for
    psoas_r/hip_flexion_r, semimem_r/knee_angle_r, tib_ant_r/ankle_angle_r.
    Also print the anatomical sanity of the resulting applied torque sign.
 3. ActiveForceLengthCurve access: property fetch + calcValue at sample
    normalized CE lengths (0.5, 1.0, 1.4, 1.8).
 4. hasattr(osim, 'MomentArm') (candidate independent API route).
 5. Model coordinate default values for the 16 campaign coordinates.

Run with: D:/Anaconda/envs/myo/python.exe -I probe_targets2.py
"""
import json
import os
import sys

import opensim as osim

MODEL = r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\gait2392_simbody.osim"
CONTRACT = (r"D:\GitHub\Bipedal_Robot\Code\Matlab\Mesh_Optimization\Functional_Routing_20261027"
            r"\targets_20261103\target_contract.json")

print("OPENSIM_VERSION=%s" % osim.GetVersion())

with open(CONTRACT, "r", encoding="utf-8") as fh:
    contract = json.load(fh)

# ---- 1. muscle census -------------------------------------------------------
model = osim.Model(MODEL)
msl_set = model.getMuscles()
print("muscle count:", msl_set.getSize())
classes = {}
byname = {}
for i in range(msl_set.getSize()):
    m = msl_set.get(i)
    classes[m.getConcreteClassName()] = classes.get(m.getConcreteClassName(), 0) + 1
    byname[m.getName()] = m
print("classes:", classes)

missing = []
for g in contract["groups"]:
    for mname in g["stockMuscles"]:
        if mname not in byname:
            missing.append((g["group"], mname))
print("contract muscles missing from model:", missing)

# ---- 2. computeMomentArm sign convention ------------------------------------
state = model.initSystem()


def realize(pos_or_vel):
    # 4.4.1 binding gotcha: model.getMultibodySystem() returns a bare
    # SwigPyObject; use Model.realizePosition/realizeVelocity instead.
    if pos_or_vel == "pos":
        model.realizePosition(state)
    else:
        model.realizeVelocity(state)


def set_coord(name, val_rad):
    model.getCoordinateSet().get(name).setValue(state, val_rad)


def fd_dl_dq(mname, coord_name, h=1.0e-5):
    m = byname[mname]
    set_coord(coord_name, 0.0 + h)
    realize("pos")
    lp = m.getLength(state)
    set_coord(coord_name, 0.0 - h)
    realize("pos")
    lm = m.getLength(state)
    return (lp - lm) / (2.0 * h)


def probe_ma(mname, coord_name):
    m = byname[mname]
    set_coord(coord_name, 0.0)
    realize("vel")
    ma = m.computeMomentArm(state, model.getCoordinateSet().get(coord_name))
    fd = fd_dl_dq(mname, coord_name)
    print("%-12s about %-16s: computeMomentArm=%+.6e  FD dL/dq=%+.6e  "
          "ratio(ma/fd)=%+.4f" % (mname, coord_name, ma, fd,
                                  ma / fd if fd != 0 else float("nan")))


probe_ma("psoas_r", "hip_flexion_r")
probe_ma("semimem_r", "knee_angle_r")
probe_ma("tib_ant_r", "ankle_angle_r")
probe_ma("vas_lat_r", "knee_angle_r")
probe_ma("add_long_r", "hip_adduction_r")

# ---- 3. ActiveForceLengthCurve access ---------------------------------------
psoas = byname["psoas_r"]
try:
    prop = psoas.getPropertyByName("active_force_length_curve")
    obj = prop.getValueAsObject()
    curve = osim.ActiveForceLengthCurve.safeDownCast(obj)
    print("curve ok:", curve is not None, curve.getConcreteClassName())
    for q in (0.35, 0.5, 1.0, 1.4, 1.8):
        v = osim.Vector(1, q)
        print("  fl_active(%+.2f) = %.6f" % (q, curve.calcValue(v)))
except Exception as exc:  # noqa: BLE001 - probe prints anything that fails
    print("curve property access FAILED:", exc)

print("hasattr(osim,'MomentArm'):", hasattr(osim, "MomentArm"))
print("muscle props of psoas_r: Fmax=%.1f lof=%.4f tsl=%.4f pennAtOpt=%.3f deg"
      % (psoas.getMaxIsometricForce(), psoas.getOptimalFiberLength(),
         psoas.getTendonSlackLength(), psoas.getPennationAngleAtOptimal()))

# ---- 4/5. coordinate defaults ------------------------------------------------
cnames = ["pelvis_tilt", "pelvis_list", "pelvis_rotation", "pelvis_tx",
          "pelvis_ty", "pelvis_tz", "lumbar_extension", "lumbar_bending",
          "lumbar_rotation", "hip_flexion_r", "hip_adduction_r",
          "hip_rotation_r", "knee_angle_r", "ankle_angle_r", "subtalar_angle_r",
          "mtp_angle_r"]
for cn in cnames:
    c = model.getCoordinateSet().get(cn)
    print("coord %-18s default=%+.6f range=[%+.7f %+.7f] clamped=%s locked=%s"
          % (cn, c.getDefaultValue(), c.getRangeMin(), c.getRangeMax(),
             c.getClamped(), c.getLocked()))

# ---- 6. sample full muscle parameter dump for one group ----------------------
for mname in ("semimem_r", "semiten_r"):
    m = byname[mname]
    print("%-10s Fmax=%.1f lof=%.4f tsl=%.4f" % (
        mname, m.getMaxIsometricForce(), m.getOptimalFiberLength(),
        m.getTendonSlackLength()))

print("PROBE_DONE")
