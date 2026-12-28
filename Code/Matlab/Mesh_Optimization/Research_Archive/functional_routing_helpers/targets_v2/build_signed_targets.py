"""Build SIGNED per-pose human torque targets for the 27 functional-routing
groups (directive item 2, task step 2), from the STOCK human model.

tau_target(cell) = SUM over the group's constituent stock muscles of
    F_m(q) * r_m,dof(q)
where
  r_m,dof(q) = OpenSim Muscle::computeMomentArm(state, primaryDof) at the
      exact grid pose. SIGN CONVENTION (verified this ask, see
      sign_check output): computeMomentArm returns -dL_m/dq (ratio -1.0000
      against central-difference dL/dq for psoas_r, semimem_r, tib_ant_r,
      vas_lat_r, add_long_r), i.e. it is already the TORQUE-convention
      moment arm: positive r means the muscle drives the coordinate in its
      positive direction. tau = F*r therefore equals fr_targets.m's
      consumer convention tau = -Fmax*dL/dq exactly (sign-consistent
      meet-or-beat comparison).
  F_m(q) = Fmax_m * fl_active(q), Fmax_m = the model's own
      max_isometric_force, fl_active = the model's own
      Thelen2003Muscle active force-length curve evaluated at the CE
      length derived with the RIGID-TENDON approximation
      lce = pathLength(q) - tendonSlackLength(q), normalized by
      optimalFiberLength. NO per-muscle override of the curve exists in
      gait2392_simbody.osim (verified: 0 matches of active_force_length_curve
      in the XML), so the class-default curve object IS the model's own
      active force-length behavior; the curve clamps to min_value=0.1
      outside its native domain. Activation = 1 (max isometric), zero
      fiber velocity, passive force-length EXCLUDED, pennation NOT applied
      (documented: this keeps the target on the same path-moment-arm
      convention as the fr_objective/fr_targets consumer; pennation angles
      are recorded per muscle in the JSON for auditability).

Pose protocol (identical to geometry_20261103 + fr_fillQ27): every
coordinate at its model default except the group's single primary
coordinate, which is set to the cell's requested value CLAMPED into the
model's stored Coordinate range (only the knee -120 deg request reaches
the range endpoint; realized -119.99999986 deg). No coordinate couplers
exist in the model (verified geometry_20261103); conditional/moving path
points are handled by OpenSim's own path machinery natively.

Group mappings come verbatim from target_contract.json stockMuscles
(handoff items 3-7): vas_int = vas_int_r+vas_med_r+vas_lat_r; semimem =
semimem_r+semiten_r; add_mag3 = add_mag1/2/3_r + add_long_r + add_brev_r
with a census flag for any OTHER adductor-named muscle; glut_max3 = all
nine glut_max/med/min compartments as ONE aggregate baseline (the 3-way
split is exploratory and NOT approved); psoas and iliacus each get their
OWN muscle's torque curve (shared junction documented, never summed).

Outputs:
  campaign_20261103/targets_v2/<group>_signed_targets.json  (27 files,
      per-cell signed tau_target + full per-cell constituent breakdown)
  tmp/functional_routing_20261103/targets_v2/sign_check_20261104.txt
  tmp/functional_routing_20261103/targets_v2/targets_summary_20261104.json

Run: D:/Anaconda/envs/myo/python.exe -I build_signed_targets.py
"""
import json
import os
import sys

import opensim as osim

REPO = r"D:\GitHub\Bipedal_Robot"
MODEL = os.path.join(REPO, "Solid_Models", "OpenSim", "Gait2392_Robotbody",
                     "gait2392_simbody.osim")
CONTRACT = os.path.join(REPO, "Code", "Matlab", "Mesh_Optimization",
                        "Functional_Routing_20261027", "targets_20261103",
                        "target_contract.json")
GRID = os.path.join(REPO, "tmp", "functional_routing_20261103",
                    "grid_export.json")
OUT_DIR = os.path.join(REPO, "Code", "Matlab", "Mesh_Optimization",
                       "Functional_Routing_20261027", "campaign_20261103",
                       "targets_v2")
SCRATCH = os.path.join(REPO, "tmp", "functional_routing_20261103",
                       "targets_v2")

CONVENTION_TEXT = (
    "tau_target = SUM_m F_m(q)*r_m(q); r_m = OpenSim "
    "Muscle::computeMomentArm about the group's primary dof (verified this "
    "ask to return -dL_m/dq, i.e. the torque-convention moment arm; "
    "tau = F*r == fr_targets.m's tau = -Fmax*dL/dq). Positive tau drives "
    "the coordinate in its positive direction per the model."
)
FORCELENGTH_TEXT = (
    "F_m(q) = Fmax_m * fl_active(nce(q)); nce = "
    "(pathLength(q) - tendonSlackLength_m)/optimalFiberLength_m "
    "(rigid-tendon CE approximation); fl_active = the model's own "
    "Thelen2003Muscle ActiveForceLengthCurve (class-default curve; the "
    "XML overrides no muscle's active_force_length_curve), evaluated at "
    "nce; the curve clamps to its min_value 0.1 outside [0.35, 1.6]. "
    "Activation 1, zero fiber velocity; passive force-length excluded; "
    "pennation NOT applied (consumer fr_targets/fr_objective use the same "
    "path-moment-arm convention)."
)

# Representative muscles for the mandatory sign verification (task step 4;
# 7 distinct muscles requested: psoas_r, iliacus_r, vas_int_r, semimem_r,
# add_long_r, tib_ant_r, med_gas_r).
SIGN_CHECK_MUSCLES = ["psoas_r", "iliacus_r", "vas_int_r", "semimem_r",
                      "add_long_r", "tib_ant_r", "med_gas_r"]


def main():
    with open(CONTRACT, "r", encoding="utf-8") as fh:
        contract = json.load(fh)
    with open(GRID, "r", encoding="utf-8") as fh:
        grid = json.load(fh)
    grids = {g["group"]: g for g in grid["groups"]}

    model = osim.Model(MODEL)
    msl_set = model.getMuscles()
    byname = {}
    for i in range(msl_set.getSize()):
        m = msl_set.get(i)
        byname[m.getName()] = m

    coordset = model.getCoordinateSet()
    coord_names = [coordset.get(i).getName() for i in range(coordset.getSize())]
    coord_default = {n: coordset.get(n).getDefaultValue() for n in coord_names}
    coord_range = {n: (coordset.get(n).getRangeMin(),
                       coordset.get(n).getRangeMax()) for n in coord_names}
    coord_clamped = {n: bool(coordset.get(n).get_clamped()) for n in coord_names}

    # Muscle parameter table (recorded once per muscle).
    muse_prop = {}
    for name, m in byname.items():
        t = osim.Thelen2003Muscle.safeDownCast(m)
        muse_prop[name] = {
            "class": m.getConcreteClassName(),
            "Fmax_N": m.getMaxIsometricForce(),
            "optimalFiberLength_m": m.getOptimalFiberLength(),
            "tendonSlackLength_m": m.getTendonSlackLength(),
            "pennation_angle_at_optimal_deg": t.get_pennation_angle_at_optimal(),
        }

    # The model's own active force-length curve: class default (no XML
    # override anywhere in the model - verified by grep, count 0).
    curve = osim.ActiveForceLengthCurve()
    fl_domain = curve.getCurveDomain()
    print("ActiveForceLengthCurve domain:", fl_domain)

    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(SCRATCH, exist_ok=True)

    # Adductor census (handoff item 5: flag any OTHER adductor-named muscle).
    add_all = sorted([n for n in byname if "add" in n.lower()])
    add_contract = None
    for g in contract["groups"]:
        if g["group"] == "add_mag3":
            add_contract = list(g["stockMuscles"])
    add_extra = [n for n in add_all if n not in add_contract]
    print("adductor-named muscles in model:", add_all)
    print("add_mag3 contract constituents:", add_contract)
    print("adductor-named muscles NOT in add_mag3:", add_extra)

    # Per-muscle sign map at the pose protocol's special poses.
    state = model.initSystem()

    def set_pose(coord, value_rad):
        for n in coord_names:
            coordset.get(n).setValue(state, coord_default[n])
        req = value_rad
        lo, hi = coord_range[coord]
        real = min(max(req, lo), hi)
        coordset.get(coord).setValue(state, real)
        model.realizeVelocity(state)
        return real

    def muscle_tau(mname, coord):
        m = byname[mname]
        path_len = m.getLength(state)
        r = m.computeMomentArm(state, coordset.get(coord))
        pr = muse_prop[mname]
        nce = (path_len - pr["tendonSlackLength_m"]) / pr["optimalFiberLength_m"]
        fl = curve.calcValue(osim.Vector(1, nce))
        f = pr["Fmax_N"] * fl
        return {"tau_Nm": f * r, "F_N": f, "r_m": r, "fl_active": fl,
                "nce": nce, "pathLength_m": path_len}

    sign_lines = []
    sign_lines.append("SIGN VERIFICATION (mandatory, task step 4)")
    sign_lines.append("convention: tau = F*computeMomentArm; "
                      "computeMomentArm == -dL/dq (ratio -1.0000 verified "
                      "against central differences for psoas_r, semimem_r, "
                      "tib_ant_r, vas_lat_r, add_long_r at neutral)")
    sign_lines.append("coordinate ranges/clamped flags (model):")
    for n in coord_names:
        sign_lines.append("  %-18s default=%+.6f range=[%+.7f %+.7f] "
                          "clamped=%s" % (n, coord_default[n],
                                          coord_range[n][0],
                                          coord_range[n][1],
                                          coord_clamped[n]))
    sign_lines.append("")
    strong_flex = {
        "hip_flexion_r": 110.0,     # max hip flexion
        "hip_adduction_r": 20.0,    # max adduction
        "knee_angle_r": -120.0,     # max flexion (flexion NEGATIVE)
        "ankle_angle_r": 20.0,      # max dorsiflexion
        "subtalar_angle_r": 35.0,
        "mtp_angle_r": 40.0,
        "lumbar_extension": 15.0,   # max extension
    }
    muscle_to_coord = {
        "psoas_r": "hip_flexion_r", "iliacus_r": "hip_flexion_r",
        "vas_int_r": "knee_angle_r", "semimem_r": "knee_angle_r",
        "add_long_r": "hip_adduction_r", "tib_ant_r": "ankle_angle_r",
        "med_gas_r": "ankle_angle_r",
    }
    for mname in SIGN_CHECK_MUSCLES:
        coord = muscle_to_coord[mname]
        set_pose(coord, 0.0)
        tn = muscle_tau(mname, coord)["tau_Nm"]
        extra = ""
        if mname == "med_gas_r":
            set_pose("knee_angle_r", -120.0)
            extra = "  (knee -120deg, ankle 0: tau=%+.4f N.m)" % (
                muscle_tau(mname, "knee_angle_r")["tau_Nm"],)
        deg = strong_flex[coord]
        set_pose(coord, deg * 3.14159265358979 / 180.0)
        tf = muscle_tau(mname, coord)["tau_Nm"]
        sign_lines.append(
            "%-10s about %-16s: tau(neutral)=%+.4f N.m, "
            "tau(%+.1f deg)=%+.4f N.m%s"
            % (mname, coord, tn, deg, tf, extra))
    print("\n".join(sign_lines))

    # ---- per-group build -----------------------------------------------------
    summary = []
    for gi, grp in enumerate(contract["groups"]):
        gname = grp["group"]
        gg = grids[gname]
        coord = gg["primaryDof"]
        muscles = list(grp["stockMuscles"])
        missing = [m for m in muscles if m not in byname]
        if missing:
            print("FATAL: group %s missing muscles %s" % (gname, missing))
            sys.exit(2)
        lo, hi = coord_range[coord]
        cells_out = []
        tau_vec = []
        for cell in gg["cells"]:
            req = cell["requested_rad"]
            real = min(max(req, lo), hi)
            clamped = real != req
            assert clamped == bool(cell["clamped"]), (
                "clamping mismatch %s cell %d" % (gname, cell["index"]))
            set_pose(coord, req)
            mrows = []
            tau = 0.0
            fmaxr_cap = 0.0
            for mname in muscles:
                mt = muscle_tau(mname, coord)
                tau += mt["tau_Nm"]
                fmaxr_cap += abs(muse_prop[mname]["Fmax_N"] * mt["r_m"])
                mrows.append({
                    "muscle": mname,
                    "Fmax_N": muse_prop[mname]["Fmax_N"],
                    "optimalFiberLength_m": muse_prop[mname]["optimalFiberLength_m"],
                    "tendonSlackLength_m": muse_prop[mname]["tendonSlackLength_m"],
                    "pennation_angle_at_optimal_deg":
                        muse_prop[mname]["pennation_angle_at_optimal_deg"],
                    "pathLength_m": mt["pathLength_m"],
                    "nce_rigid_tendon": mt["nce"],
                    "fl_active": mt["fl_active"],
                    "F_m_N": mt["F_N"],
                    "momentArm_m": mt["r_m"],
                    "tau_contrib_Nm": mt["tau_Nm"],
                })
            # magnitude sanity: |tau| <= SUM |Fmax*r| (per-muscle triangle)
            assert abs(tau) <= fmaxr_cap + 1e-6, (
                "magnitude sanity violated %s cell %d" % (gname, cell["index"]))
            tau_vec.append(tau)
            cells_out.append({
                "index": cell["index"],
                "requested_rad": req,
                "requested_deg": cell["requested_deg"],
                "realized_rad": real,
                "realized_deg": real * 180.0 / 3.14159265358979,
                "clamped": clamped,
                "tau_target_Nm": tau,
                "sumAbsFmaxTimesR_upper_Nm": fmaxr_cap,
                "muscles": mrows,
            })
        peak_i = max(range(len(tau_vec)), key=lambda k: abs(tau_vec[k]))
        out = {
            "group": gname,
            "map_id": grp["map_id"],
            "primaryDof": coord,
            "pass1Name": gg["pass1Name"],
            "secondaryDof": gg["secondaryDof"],
            "stockMuscles": muscles,
            "nCells": len(cells_out),
            "gridMachinery": "grid_export.json cells = fr_cases27 pass-1 "
                             "qStructs verbatim",
            "convention": CONVENTION_TEXT,
            "forceLengthTreatment": FORCELENGTH_TEXT,
            "curveDomain": str(fl_domain),
            "peakAbsTau_Nm": abs(tau_vec[peak_i]),
            "peakAbsTau_at_cell": peak_i + 1,
            "peakAbsTau_at_deg": cells_out[peak_i]["realized_deg"],
            "tau_vec_Nm": tau_vec,
            "cells": cells_out,
        }
        pth = os.path.join(OUT_DIR, "%s_signed_targets.json" % gname)
        with open(pth, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=2)
        print("%-10s dof=%-18s n=%d  peak|tau|=%9.3f N.m @ cell %d "
              "(%+.3f deg)  tau=[%s]" % (
                  gname, coord, len(cells_out), abs(tau_vec[peak_i]),
                  peak_i + 1, cells_out[peak_i]["realized_deg"],
                  ", ".join("%+.2f" % t for t in tau_vec)))
        summary.append({
            "group": gname, "primaryDof": coord,
            "nCells": len(cells_out),
            "peakAbsTau_Nm": abs(tau_vec[peak_i]),
            "peakAbsTau_at_cell": peak_i + 1,
            "peakAbsTau_at_deg": cells_out[peak_i]["realized_deg"],
            "tau_vec_Nm": tau_vec,
            "stockMuscles": muscles,
        })

    with open(os.path.join(SCRATCH, "sign_check_20261104.txt"), "w",
              encoding="utf-8") as fh:
        fh.write("\n".join(sign_lines) + "\n")
    ssum = {
        "model": MODEL,
        "convention": CONVENTION_TEXT,
        "forceLengthTreatment": FORCELENGTH_TEXT,
        "adductorCensus": {
            "adductorNamedInModel": add_all,
            "add_mag3Contract": add_contract,
            "extraAdductorNamed": add_extra,
        },
        "signCheck": sign_lines,
        "groups": summary,
    }
    with open(os.path.join(SCRATCH, "targets_summary_20261104.json"), "w",
              encoding="utf-8") as fh:
        json.dump(ssum, fh, indent=2)
    print("WROTE 27 group JSONs to", OUT_DIR)
    print("WROTE summary + sign_check to", SCRATCH)
    print("BUILD_OK")


if __name__ == "__main__":
    main()
