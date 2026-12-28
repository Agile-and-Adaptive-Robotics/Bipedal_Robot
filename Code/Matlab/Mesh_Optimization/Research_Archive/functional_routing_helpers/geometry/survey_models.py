"""Survey joints, bodies, coordinates, and attention muscles of both models.
Read-only. Writes survey JSON to scratch. Geometry extraction campaign 2026-11-03.
"""
import opensim as osim
import json

MODELS = {
    "robotbody": "D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_robotbody.osim",
    "simbody": "D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim",
}

out = {}
for tag, path in MODELS.items():
    m = osim.Model(path)
    _st = m.initSystem()  # connects all sockets/joints
    rec = {"bodies": [], "joints": [], "coords": []}
    for i in range(m.getBodySet().getSize()):
        b = m.getBodySet().get(i)
        rec["bodies"].append(b.getName())
    for i in range(m.getJointSet().getSize()):
        j = m.getJointSet().get(i)
        jr = {"name": j.getName(), "type": j.getConcreteClassName(),
              "parent": j.getParentFrame().getName(), "child": j.getChildFrame().getName(),
              "coords": []}
        for k in range(j.numCoordinates()):
            c = j.get_coordinates(k)
            jr["coords"].append({"name": c.getName(),
                                 "range": [c.getRangeMin(), c.getRangeMax()],
                                 "default": c.getDefaultValue(),
                                 "clamped": c.getDefaultClamped()})
        rec["joints"].append(jr)
    for i in range(m.getCoordinateSet().getSize()):
        c = m.getCoordinateSet().get(i)
        rec["coords"].append({"name": c.getName(),
                              "range": [c.getRangeMin(), c.getRangeMax()],
                              "default": c.getDefaultValue()})
    # muscles of interest
    mo = ["ercspn_r", "intobl_r", "extobl_r", "tfl_r", "vas_med_r", "vas_int_r",
          "vas_lat_r", "rect_fem_r", "soleus_r", "flex_dig_r", "flex_hal_r",
          "ext_dig_r", "ext_hal_r", "per_brev_r", "per_long_r", "psoas_r",
          "iliacus_r", "glut_max3_r", "add_mag3_r", "bifemlh_r", "semimem_r",
          "sar_r", "grac_r", "bifemsh_r", "med_gas_r", "lat_gas_r", "tib_post_r", "tib_ant_r", "per_tert_r"]
    rec["muscles"] = {}
    allmus = set()
    for i in range(m.getMuscles().getSize()):
        allmus.add(m.getMuscles().get(i).getName())
    rec["all_muscles"] = sorted(allmus)
    for name in mo:
        if name in allmus:
            mus = m.getMuscles().get(name)
            gp = mus.getGeometryPath()
            pps = gp.getPathPointSet()
            pts = []
            for k in range(pps.getSize()):
                p = pps.get(k)
                pr = {"idx": k, "name": p.getName(), "type": p.getConcreteClassName(),
                      "body": p.getBodyName()}
                if isinstance(p, osim.ConditionalPathPoint):
                    pr["coordinate"] = p.getCoordinate().getName()
                    pr["range"] = [p.getRangeMin(), p.getRangeMax()]
                if isinstance(p, osim.MovingPathPoint):
                    pr["x_coord"] = p.getXCoordinate().getName()
                    pr["y_coord"] = p.getYCoordinate().getName()
                    pr["z_coord"] = p.getZCoordinate().getName()
                pts.append(pr)
            wraps = gp.getWrapSet()
            rec["muscles"][name] = {"npoints": pps.getSize(), "points": pts,
                                    "nwraps": wraps.getSize()}
        else:
            rec["muscles"][name] = {"missing": True}
    out[tag] = rec

with open("D:/GitHub/Bipedal_Robot/tmp/functional_routing_20261103/geometry/survey_models.json", "w") as f:
    json.dump(out, f, indent=1)
print("survey written")
for tag in out:
    r = out[tag]
    print(tag, "bodies:", len(r["bodies"]), "joints:", len(r["joints"]), "muscles:", len(r["all_muscles"]))
    print("  missing:", [n for n, v in r["muscles"].items() if v.get("missing")])
    wr = [(n, v["nwraps"]) for n, v in r["muscles"].items() if not v.get("missing") and v["nwraps"]]
    print("  muscles with wraps:", wr)
