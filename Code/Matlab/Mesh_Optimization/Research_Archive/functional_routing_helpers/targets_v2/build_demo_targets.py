#!/usr/bin/env python
"""Signed per-pose torque targets for the DEMO (gate) case grids.

Same computation as build_signed_targets.py (tau = SUM_m F_m(q) * r_m(q),
r = OpenSim computeMomentArm == -dL/dq, F_m = Fmax * active force-length at
the rigid-tendon CE length), but the grids come from grid_demo_export.json
(fr_cases demo pass-1 qStructs verbatim, ALL coordinate values per cell, so
paired-profile cases are reconstructed exactly) and the muscle sets come
from each demo case's own stockMuscles. Writes
targets_v2/<demo_name>_signed_targets.json in the same schema so
fr_loadSignedTargets accepts the demo names directly.

Run with D:/Anaconda/envs/myo/python.exe.
"""
import json
import os
import sys

import opensim as osim

MODEL = ("D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/"
         "gait2392_simbody.osim")
GRID = ("D:/GitHub/Bipedal_Robot/tmp/functional_routing_20261103/"
        "grid_demo_export.json")
OUT_DIR = ("D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/"
           "Functional_Routing_20261027/campaign_20261103/targets_v2")

CONVENTION_TEXT = (
    "tau = F*computeMomentArm; positive tau drives the primary coordinate "
    "in its positive direction per the model; computeMomentArm == -dL/dq "
    "(ratio -1.0000 verified against central differences)")
FORCELENGTH_TEXT = (
    "F_m = Fmax * ActiveForceLengthCurve(nce), "
    "nce = (pathLength - tendonSlack)/optimalFiberLength (rigid-tendon "
    "approximation), class-default curve, flat-clamped outside its domain; "
    "activation 1, zero velocity, passive excluded, pennation not applied")


def main():
    with open(GRID, "r", encoding="utf-8") as fh:
        grid = json.load(fh)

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

    muse_prop = {}
    for name, m in byname.items():
        muse_prop[name] = {
            "Fmax_N": m.getMaxIsometricForce(),
            "optimalFiberLength_m": m.getOptimalFiberLength(),
            "tendonSlackLength_m": m.getTendonSlackLength(),
        }
    curve = osim.ActiveForceLengthCurve()
    fl_domain = curve.getCurveDomain()
    state = model.initSystem()

    def set_pose_from_q(q):
        for n in coord_names:
            coordset.get(n).setValue(state, coord_default[n])
        realized = {}
        for n, v in q.items():
            lo, hi = coord_range[n]
            real = min(max(float(v), lo), hi)
            coordset.get(n).setValue(state, real)
            realized[n] = real
        model.realizeVelocity(state)
        return realized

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

    for case in grid["cases"]:
        cname = case["name"]
        coord = case["primaryDof"]
        muscles = case["stockMuscles"]
        if isinstance(muscles, str):
            muscles = [muscles]   # jsonencode of a char row = one string
        muscles = [str(m) for m in muscles]
        missing = [m for m in muscles if m not in byname]
        if missing:
            print("FATAL: demo case %s missing muscles %s" % (cname, missing))
            sys.exit(2)
        cells_out = []
        tau_vec = []
        for cell in case["cells"]:
            realized = set_pose_from_q(cell["q"])
            real = realized.get(coord, float(cell["requested_rad"]))
            clamped = abs(real - float(cell["requested_rad"])) > 1e-12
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
                    "pathLength_m": mt["pathLength_m"],
                    "nce_rigid_tendon": mt["nce"],
                    "fl_active": mt["fl_active"],
                    "F_m_N": mt["F_N"],
                    "momentArm_m": mt["r_m"],
                    "tau_contrib_Nm": mt["tau_Nm"],
                })
            assert abs(tau) <= fmaxr_cap + 1e-6, (
                "magnitude sanity violated %s cell %d" % (cname, cell["index"]))
            tau_vec.append(tau)
            cells_out.append({
                "index": cell["index"],
                "requested_rad": float(cell["requested_rad"]),
                "requested_deg": float(cell["requested_deg"]),
                "realized_rad": real,
                "realized_deg": real * 180.0 / 3.14159265358979,
                "clamped": bool(clamped),
                "tau_target_Nm": tau,
                "sumAbsFmaxTimesR_upper_Nm": fmaxr_cap,
                "muscles": mrows,
            })
        peak_i = max(range(len(tau_vec)), key=lambda k: abs(tau_vec[k]))
        out = {
            "group": cname,
            "map_id": case.get("mapId"),
            "primaryDof": coord,
            "stockMuscles": muscles,
            "nCells": len(cells_out),
            "gridMachinery": "grid_demo_export.json cells = fr_cases demo "
                             "pass-1 qStructs verbatim",
            "convention": CONVENTION_TEXT,
            "forceLengthTreatment": FORCELENGTH_TEXT,
            "curveDomain": str(fl_domain),
            "peakAbsTau_Nm": abs(tau_vec[peak_i]),
            "peakAbsTau_at_cell": peak_i + 1,
            "tau_vec_Nm": tau_vec,
            "cells": cells_out,
            "isDemoGrid": True,
        }
        pth = os.path.join(OUT_DIR, cname + "_signed_targets.json")
        with open(pth, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
        print("%-16s dof %-16s peak |tau| %8.3f N.m -> %s"
              % (cname, coord, abs(tau_vec[peak_i]), pth))
    print("demo targets complete")


if __name__ == "__main__":
    main()
