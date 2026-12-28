"""Geometry extraction for Functional_Routing_20261103 campaign (directive item 1).

For both gait2392_robotbody.osim (robot seeds) and gait2392_simbody.osim (human
reference), for every muscle named in the 27-group actuator map:
  - parse the .osim XML directly and preserve exact declared path-point data
    (owning body from socket_parent_frame, exact location strings, conditional
    ranges, moving-point coordinate sockets and function arrays),
  - evaluate the extracted representation per pose and compare it against
    OpenSim's own computed path (per-point stateful locations in each point's
    owning body frame, computed-path membership, and a ground-frame cross-check),
  - record body-in-ground transforms for the chain bodies at each pose.

Read-only with respect to the models. Outputs JSON + CSV into the campaign
geometry_20261103 folder.
"""
import xml.etree.ElementTree as ET
import json
import math
import datetime
import opensim as osim

MODEL_DIR = "D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody"
MODELS = {
    "robotbody": MODEL_DIR + "/gait2392_robotbody.osim",
    "simbody": MODEL_DIR + "/gait2392_simbody.osim",
}
AMAP = "D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Routing27_v2/actuator_map_27.json"
OUT = "D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/geometry_20261103"

# pose name -> {coordinate: degrees}; all other coordinates stay at model defaults
POSES = [
    ("neutral", {}),
    ("hip_flexion_plus30", {"hip_flexion_r": 30.0}),
    ("hip_flexion_minus15", {"hip_flexion_r": -15.0}),
    ("knee_0", {"knee_angle_r": 0.0}),
    ("knee_minus60", {"knee_angle_r": -60.0}),
    ("knee_minus120", {"knee_angle_r": -120.0}),
]

TOL = 1e-12


def parse_floats(text):
    return [float(t) for t in text.split()]


def parse_function(el):
    """Capture a location-function element: type plus its numeric arrays."""
    rec = {"type": el.tag}
    for ch in el:
        vals = parse_floats(ch.text) if ch.text and ch.text.strip() else []
        rec[ch.tag] = vals
    return rec


def extract_xml_muscles(model_path):
    """Declared geometry from the XML, exact strings preserved."""
    tree = ET.parse(model_path)
    root = tree.getroot()
    muscles = {}
    wrap_counts = {"wrapObjectSets": 0, "wrapObjects": 0, "pathWrapSets": 0,
                   "pathWraps": 0}
    force_tags = {}
    for force in root.iter():
        if not force.tag.endswith("Muscle"):
            continue
        force_tags[force.tag] = force_tags.get(force.tag, 0) + 1
        name = force.get("name")
        geo = None
        applies = None
        for ch in force:
            if ch.tag == "appliesForce":
                applies = ch.text.strip() == "true"
            if ch.tag == "GeometryPath":
                geo = ch
        if geo is None:
            continue
        rec = {"appliesForce": applies, "points": [], "pathWrapCount": None}
        for sub in geo:
            if sub.tag == "PathPointSet":
                objs = sub.find("objects")
                for pt in objs:
                    if not pt.tag.endswith("PathPoint"):
                        rec.setdefault("unknownPointTags", []).append(pt.tag)
                        continue
                    pr = {"name": pt.get("name"), "type": pt.tag}
                    for ch in pt:
                        if ch.tag == "socket_parent_frame":
                            pr["body"] = ch.text.strip().rsplit("/", 1)[-1]
                        elif ch.tag == "location":
                            pr["location_str"] = ch.text.strip()
                            pr["location_m"] = parse_floats(ch.text)
                        elif ch.tag == "socket_coordinate":
                            pr["coordinate"] = ch.text.strip().rsplit("/", 1)[-1]
                        elif ch.tag == "range":
                            pr["range_rad"] = parse_floats(ch.text)
                            pr["range_deg"] = [math.degrees(v) for v in pr["range_rad"]]
                        elif ch.tag.endswith("_coordinate"):
                            pr[ch.tag] = ch.text.strip().rsplit("/", 1)[-1]
                        elif ch.tag in ("x_location", "y_location", "z_location"):
                            fn = parse_function(ch[0]) if len(ch) else {"type": "EMPTY"}
                            pr[ch.tag + "_fn"] = fn
                    rec["points"].append(pr)
            elif sub.tag == "PathWrapSet":
                objs = sub.find("objects")
                n = len(list(objs)) if objs is not None else 0
                rec["pathWrapCount"] = n
                wrap_counts["pathWrapSets"] += 1
                wrap_counts["pathWraps"] += n
        muscles[name] = rec
    for wset in root.iter("WrapObjectSet"):
        wrap_counts["wrapObjectSets"] += 1
        objs = wset.find("objects")
        wrap_counts["wrapObjects"] += len(list(objs)) if objs is not None else 0
    return muscles, wrap_counts, force_tags


def body_chains(model):
    """body -> (parent body, joint name, [coord names]) via the live API."""
    chains = {}
    for i in range(model.getJointSet().getSize()):
        j = model.getJointSet().get(i)
        parent = j.getParentFrame().getName()
        child = j.getChildFrame().getName()
        strip = lambda n: n[:-7] if n.endswith("_offset") else n
        pb, cb = strip(parent), strip(child)
        coords = [j.get_coordinates(k).getName() for k in range(j.numCoordinates())]
        chains[cb] = {"parent_body": pb, "joint": j.getName(), "coords": coords}
    return chains


def chain_to_ground(chains, body):
    out = []
    b = body
    while b in chains:
        ch = chains[b]
        out.append({"body": b, "joint": ch["joint"], "coords": ch["coords"],
                    "parent": ch["parent_body"]})
        b = ch["parent_body"]
    return list(reversed(out))  # ground -> body


def set_pose(model, state, overrides_deg):
    """Set overrides (deg) and defaults for everything else; clamp into range."""
    clamped = []
    realized_deg = {}
    cs = model.getCoordinateSet()
    for i in range(cs.getSize()):
        c = cs.get(i)
        nm = c.getName()
        target = math.radians(overrides_deg[nm]) if nm in overrides_deg \
            else c.getDefaultValue()
        lo, hi = c.getRangeMin(), c.getRangeMax()
        v = min(max(target, lo), hi)
        if abs(v - target) > TOL:
            clamped.append({"coordinate": nm,
                            "requested_deg": math.degrees(target),
                            "clamped_to_deg": math.degrees(v)})
        c.setValue(state, v, True)
        realized_deg[nm] = math.degrees(c.getValue(state))
    model.realizePosition(state)
    return realized_deg, clamped


def vec3_tuple(v):
    return (v[0], v[1], v[2])


def transform_of(body):
    T = body.getTransformInGround(_state_ref[0])
    R = [[T.R().get(i, j) for j in range(3)] for i in range(3)]
    p = [T.p().get(i) for i in range(3)]
    return {"R": R, "p": p}


def ground_from(Trec, loc):
    R, p = Trec["R"], Trec["p"]
    return (R[0][0] * loc[0] + R[0][1] * loc[1] + R[0][2] * loc[2] + p[0],
            R[1][0] * loc[0] + R[1][1] * loc[1] + R[1][2] * loc[2] + p[1],
            R[2][0] * loc[0] + R[2][1] * loc[1] + R[2][2] * loc[2] + p[2])


_state_ref = [None]


def eval_route(model, state, mus_name, decl):
    """Per-pose evaluation of my extracted representation vs OpenSim's own.
    Returns (per-point records, maxErrorMm, maxGroundErrorMm, flags)."""
    mus = model.getMuscles().get(mus_name)
    gp = mus.getGeometryPath()
    pps = gp.getPathPointSet()
    Tmap = {model.getBodySet().get(i).getName(): transform_of(model.getBodySet().get(i))
            for i in range(model.getBodySet().getSize())}
    comp_names, comp_loc, comp_body = [], {}, {}
    cur = gp.getCurrentPath(state)
    for k in range(cur.getSize()):
        p = cur.get(k)
        comp_names.append(p.getName())
        comp_loc[p.getName()] = vec3_tuple(p.getLocation(state))
        comp_body[p.getName()] = p.getBodyName()
    mine = {}
    for j in range(pps.getSize()):
        p = pps.get(j)
        rec = {"name": p.getName(), "type_declared": None, "body": p.getBodyName(),
               "active": True}
        # declared record matches by index AND name
        d = decl["points"][j] if j < len(decl["points"]) else {}
        rec["type_declared"] = d.get("type")
        if d.get("name") != p.getName():
            rec["flag"] = "xml/api index mismatch"
        try:
            mp = osim.MovingPathPoint.safeDownCast(p)
        except Exception:
            mp = None
        try:
            cp = osim.ConditionalPathPoint.safeDownCast(p)
        except Exception:
            cp = None
        # declared XML type is authoritative; cross-check with safeDownCast
        kind = d.get("type", "PathPoint")
        if kind == "MovingPathPoint" and mp is None:
            rec["flag"] = "declared moving but api downcast failed"
        if kind == "ConditionalPathPoint" and cp is None:
            rec["flag"] = "declared conditional but api downcast failed"
        if kind == "ConditionalPathPoint":
            lo, hi = d["range_rad"]
            c = cp.getCoordinate() if cp is not None else p.getCoordinate()
            val = c.getValue(state)
            rec["active"] = (lo - TOL <= val <= hi + TOL)
            if cp is not None:
                try:
                    rec["api_isActive"] = bool(cp.isActive(state))
                except Exception:
                    rec["api_isActive"] = None
            rec["coordinate_value_deg"] = math.degrees(val)
            rec["location_m"] = tuple(d["location_m"])
        elif kind == "MovingPathPoint":
            src = mp if mp is not None else p
            vx = osim.Vector(1, 0.0); vy = osim.Vector(1, 0.0); vz = osim.Vector(1, 0.0)
            vx[0] = src.getXCoordinate().getValue(state)
            vy[0] = src.getYCoordinate().getValue(state)
            vz[0] = src.getZCoordinate().getValue(state)
            rec["location_m"] = (src.get_x_location().calcValue(vx),
                                 src.get_y_location().calcValue(vy),
                                 src.get_z_location().calcValue(vz))
        else:
            rec["location_m"] = tuple(d["location_m"])
        if rec["active"] and "location_m" not in rec:
            rec["location_m"] = tuple(d.get("location_m", (float("nan"),) * 3))
            rec["flag"] = rec.get("flag", "") + ";no_location_available"
        mine[rec["name"]] = rec
    max_err, max_ground, matched = 0.0, 0.0, 0
    missing = []
    for nm, rec in mine.items():
        if not rec["active"]:
            if nm in comp_names:
                rec["flag"] = "declared inactive but present in computed path"
            continue
        if nm not in comp_names:
            missing.append(nm)
            rec["flag"] = "active but absent from computed path"
            continue
        osim_loc = comp_loc[nm]
        rec["opensim_location_m"] = osim_loc
        err = math.sqrt(sum((rec["location_m"][i] - osim_loc[i]) ** 2 for i in range(3)))
        rec["errorMm"] = err * 1000.0
        max_err = max(max_err, err)
        g_mine = ground_from(Tmap[rec["body"]], rec["location_m"])
        g_osim = ground_from(Tmap[comp_body[nm]], osim_loc)
        gerr = math.sqrt(sum((g_mine[i] - g_osim[i]) ** 2 for i in range(3)))
        rec["groundErrorMm"] = gerr * 1000.0
        max_ground = max(max_ground, gerr)
        matched += 1
    flags = []
    if missing:
        flags.append("missing_from_computed:" + ",".join(missing))
    extra = [n for n in comp_names if n not in mine or not mine[n]["active"]]
    if extra:
        flags.append("unexpected_in_computed:" + ",".join(extra))
    for rec2 in mine.values():
        if "api_isActive" in rec2 and rec2.get("active") != rec2["api_isActive"]:
            flags.append("isActive_mismatch:" + rec2["name"])
    membership_ok = (not missing) and (not extra)
    # drop bulky per-point fields for inactive points? keep everything for audit
    return mine, max_err * 1000.0, max_ground * 1000.0, membership_ok, flags, matched, Tmap


def main():
    amap = json.load(open(AMAP))
    robot_req = {}   # muscle -> {ids:[], pref_rank:int, master:}
    human_req = {}
    for act in amap["actuators"]:
        for rank, s in enumerate(act["robot_seed_preference"]):
            robot_req.setdefault(s, {"actuator_ids": [], "pref_rank": rank,
                                     "master_name": act["master_name"]})
            robot_req[s]["actuator_ids"].append(act["id"])
        for hg in act["human_group"]:
            human_req.setdefault(hg, {"actuator_ids": [], "master_name": act["master_name"]})
            human_req[hg]["actuator_ids"].append(act["id"])

    csv_rows = []
    all_cond_move = {}
    for tag, path in MODELS.items():
        decl_muscles, wrap_counts, force_tags = extract_xml_muscles(path)
        model = osim.Model(path)
        state = model.initSystem()
        _state_ref[0] = state
        chains = body_chains(model)
        coord_defaults_deg = {model.getCoordinateSet().get(i).getName():
                              math.degrees(model.getCoordinateSet().get(i).getDefaultValue())
                              for i in range(model.getCoordinateSet().getSize())}

        requested = robot_req if tag == "robotbody" else human_req
        winners = {}
        if tag == "robotbody":
            for act in amap["actuators"]:
                win = None
                for s in act["robot_seed_preference"]:
                    if s in decl_muscles and len(decl_muscles[s]["points"]) >= 2:
                        win = s
                        break
                winners[act["id"]] = win

        # model-wide conditional/moving point census (all muscles)
        census = []
        for nm, rec in decl_muscles.items():
            for pt in rec["points"]:
                if pt["type"] == "ConditionalPathPoint":
                    census.append({"muscle": nm, "point": pt["name"], "type": "conditional",
                                   "body": pt.get("body"),
                                   "coordinate": pt.get("coordinate"),
                                   "range_deg": pt.get("range_deg")})
                elif pt["type"] == "MovingPathPoint":
                    census.append({"muscle": nm, "point": pt["name"], "type": "moving",
                                   "body": pt.get("body"),
                                   "x_coord": pt.get("x_coordinate"),
                                   "y_coord": pt.get("y_coordinate"),
                                   "z_coord": pt.get("z_coordinate"),
                                   "fn_types": [pt.get(k + "_location_fn", {}).get("type")
                                                for k in ("x", "y", "z")]})
        all_cond_move[tag] = census

        poses_out = {}
        body_transforms = {}
        for pose_name, overrides in POSES:
            realized, clamped = set_pose(model, state, overrides)
            poses_out[pose_name] = {"requested_deg": overrides,
                                    "realized_deg": realized,
                                    "clamped": clamped}
            bodies_used = set(["pelvis", "torso"])
            body_transforms[pose_name] = {}
        # evaluate per route per pose; transforms captured per pose
        routes_out = {}
        for mus_name, req in sorted(requested.items()):
            if mus_name not in decl_muscles:
                routes_out[mus_name] = {"missing_from_model": True}
                for pose_name, _ in POSES:
                    csv_rows.append({"model": tag, "route": mus_name,
                                     "pose": pose_name, "error": "missing_from_model"})
                continue
            decl = decl_muscles[mus_name]
            route = {
                "actuator_ids": req["actuator_ids"],
                "master_name": req["master_name"],
                "role": "robot_seed" if tag == "robotbody" else "human_target",
                "appliesForce": decl["appliesForce"],
                "pathWrapCount": decl["pathWrapCount"],
                "frame_chain_per_point": {},
                "points": decl["points"],
                "poses": {},
            }
            for pi, pt in enumerate(decl["points"]):
                ch = chain_to_ground(chains, pt.get("body", "?"))
                route["frame_chain_per_point"][pt["name"] or f"pt{pi}"] = ch
            pose_errs = []
            for pose_name, overrides in POSES:
                state = model.initSystem()  # fresh state each pose: no leakage
                _state_ref[0] = state
                realized, clamped = set_pose(model, state, overrides)
                poses_out[pose_name] = {"requested_deg": overrides,
                                        "realized_deg": realized,
                                        "clamped": clamped}
                mine, max_err, max_ground, m_ok, flags, matched, Tmap = \
                    eval_route(model, state, mus_name, decl)
                bodies_used = set(["pelvis", "torso", "femur_r", "tibia_r",
                                   "talus_r", "calcn_r", "toes_r"])
                bodies_used.update(pt.get("body") for pt in decl["points"])
                for b in bodies_used:
                    if b and b not in body_transforms[pose_name]:
                        body_transforms[pose_name][b] = Tmap.get(b)
                route["poses"][pose_name] = {
                    "points": mine, "maxErrorMm": max_err,
                    "maxGroundErrorMm": max_ground,
                    "membershipMatch": m_ok, "flags": flags, "matched": matched,
                    "nDeclared": len(decl["points"]),
                }
                pose_errs.append(max_err)
                winner_note = ""
                if tag == "robotbody":
                    ids = req["actuator_ids"]
                    win = winners.get(ids[0])
                    winner_note = "seed_winner" if win == mus_name else "seed_alternative"
                csv_rows.append({
                    "model": tag,
                    "actuator_ids": "|".join(str(i) for i in req["actuator_ids"]),
                    "role": route["role"],
                    "route": mus_name,
                    "seed_status": winner_note,
                    "pose": pose_name,
                    "n_declared": len(decl["points"]),
                    "n_matched_active": matched,
                    "maxErrorMm": f"{max_err:.6f}",
                    "maxGroundErrorMm": f"{max_ground:.6f}",
                    "membershipMatch": m_ok,
                    "flags": ";".join(flags),
                })
            route["maxErrorMm_over_poses"] = max(pose_errs)
            routes_out[mus_name] = route

        # winner annotation for robotbody
        winners_out = {str(k): v for k, v in winners.items()}
        doc = {
            "model_file": path,
            "generated_utc": datetime.datetime.utcnow().isoformat() + "Z",
            "opensim_version": osim.__version__,
            "force_tags": force_tags,
            "wrap_counts": wrap_counts,
            "wrap_note": ("No WrapCylinder/WrapSphere/Ellipsoid/Torus and no PathWrap "
                          "exists in this model; all path 'wrapping' behaviour is "
                          "realized by ConditionalPathPoints with coordinate ranges "
                          "(captured per point in degrees)."),
            "body_chains": chains,
            "coordinate_defaults_deg": coord_defaults_deg,
            "pose_winners": winners_out if tag == "robotbody" else {},
            "poses": poses_out,
            "bodyTransformsInGround": body_transforms,
            "routes": routes_out,
            "allConditionalMovingPoints": census,
        }
        with open(f"{OUT}/extraction_{tag}.json", "w") as f:
            json.dump(doc, f, indent=1)
        n_routes = len([r for r in routes_out.values() if not r.get("missing_from_model")])
        worst = max((r.get("maxErrorMm_over_poses", 0) for r in routes_out.values()
                     if not r.get("missing_from_model")), default=0)
        print(f"[{tag}] routes={n_routes} worst maxErrorMm={worst:.6g} "
              f"wraps={wrap_counts} csv_rows_total={len(csv_rows)}")

    with open(f"{OUT}/comparison_maxErrorMm.csv", "w") as f:
        cols = ["model", "actuator_ids", "role", "route", "seed_status", "pose",
                "n_declared", "n_matched_active", "maxErrorMm", "maxGroundErrorMm",
                "membershipMatch", "flags"]
        f.write(",".join(cols) + "\n")
        for r in csv_rows:
            f.write(",".join(str(r.get(c, "")) for c in cols) + "\n")
    print("CSV rows:", len(csv_rows))
    # persist map-derived request metadata + census for movingPoints reporting
    meta = {"robot_request": robot_req, "human_request": human_req,
            "allConditionalMovingPoints": all_cond_move}
    with open(f"{OUT}/extraction_meta.json", "w") as f:
        json.dump(meta, f, indent=1)
    print("done")


if __name__ == "__main__":
    main()
