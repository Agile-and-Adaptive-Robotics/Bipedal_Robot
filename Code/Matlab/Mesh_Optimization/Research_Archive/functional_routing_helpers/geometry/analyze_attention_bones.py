"""Bone-distance layering table + attention-item quantification.

Inputs: extraction_robotbody.json / extraction_simbody.json (from
extract_geometry.py) and the Bone_Mesh_Plots/Open_Sim_Bone_Geometry point
clouds. Outputs bone_distance_layering.csv/json and attention_items.json.
"""
import json
import math
import numpy as np

OUT = "D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/geometry_20261103"
CLOUD_DIR = "D:/GitHub/Bipedal_Robot/Code/Matlab/Bone_Mesh_Plots/Open_Sim_Bone_Geometry"

CLOUDS = {
    "Femur": CLOUD_DIR + "/Femur_Mesh_Points.txt",
    "Tibia": CLOUD_DIR + "/Tibia_Mesh_Points.txt",
    "Calcaneus": CLOUD_DIR + "/Calcaneus_Mesh_Points.txt",
    "Talus": CLOUD_DIR + "/Talus_Mesh_Points.txt",
    "Toes": CLOUD_DIR + "/Toes_Mesh_Points.txt",
    "Pelvis_R": CLOUD_DIR + "/Pelvis_R_Mesh_Points.txt",
    "Sacrum": CLOUD_DIR + "/Sacrum_Mesh_Points.txt",
    "Spine": CLOUD_DIR + "/Spine_Mesh_Points.txt",
}
# body -> candidate surface clouds (union; nearest of the candidates recorded)
BODY_CLOUDS = {
    "femur_r": ["Femur"],
    "tibia_r": ["Tibia"],
    "calcn_r": ["Calcaneus"],
    "toes_r": ["Toes"],
    "talus_r": ["Talus"],
    "pelvis": ["Pelvis_R", "Sacrum"],
    "torso": ["Spine"],
}

cloud_pts = {}
for nm, path in CLOUDS.items():
    arr = np.loadtxt(path)
    if arr.ndim == 1:
        arr = arr.reshape(1, -1)
    cloud_pts[nm] = arr

amap = json.load(open("D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Routing27_v2/actuator_map_27.json"))
rb = json.load(open(f"{OUT}/extraction_robotbody.json"))
sb = json.load(open(f"{OUT}/extraction_simbody.json"))
winners = rb["pose_winners"]


def nn_distance(loc, clouds):
    best = None
    for cname in clouds:
        pts = cloud_pts[cname]
        d = np.sqrt(((pts - np.asarray(loc)) ** 2).sum(axis=1))
        k = int(np.argmin(d))
        if best is None or d[k] < best[0]:
            best = (float(d[k]), cname, k, pts[k].tolist())
    return best  # (m, cloud, idx, nearest point)


# --- 1. layering table for the winning robot routes at neutral -------------
rows = []
detail = []
for act in amap["actuators"]:
    gid = act["id"]
    win = winners[str(gid)]
    route = rb["routes"][win]
    pts = route["points"]
    neutral_eval = route["poses"]["neutral"]["points"]
    for i, pt in enumerate(pts):
        role = "origin" if i == 0 else ("insertion" if i == len(pts) - 1
                                        else f"via{i}")
        body = pt["body"]
        # moving points have no declared location: use the neutral-pose
        # evaluated location (recorded how the location was obtained)
        if pt.get("location_m") is not None:
            loc = pt["location_m"]
            loc_src = "declared"
        else:
            loc = neutral_eval[pt["name"]]["location_m"]
            loc_src = "evaluated_at_neutral(moving_point)"
        clouds = BODY_CLOUDS.get(body)
        if clouds is None:
            d_m = None
            rec = {"cloud": "none", "note": "no cloud for body"}
        else:
            d_m, cloud, idx, near = nn_distance(loc, clouds)
            rec = {"cloud": cloud, "cloud_idx": idx,
                   "nearest_cloud_point_m": near}
        rows.append({
            "group_id": gid,
            "master_name": act["master_name"],
            "route": win,
            "attachment": pt["name"],
            "role": role,
            "owning_body": body,
            "location_source": loc_src,
            "location_m_x": loc[0],
            "location_m_y": loc[1],
            "location_m_z": loc[2],
            "bone_distance_mm": None if d_m is None else round(d_m * 1000.0, 2),
            "surface_cloud": rec["cloud"],
        })
        detail.append(dict(rows[-1], cloud_index=rec.get("cloud_idx"),
                           nearest=rec.get("nearest_cloud_point_m")))

with open(f"{OUT}/bone_distance_layering.csv", "w") as f:
    cols = ["group_id", "master_name", "route", "attachment", "role",
            "owning_body", "location_source", "location_m_x", "location_m_y",
            "location_m_z", "bone_distance_mm", "surface_cloud"]
    f.write(",".join(cols) + "\n")
    for r in rows:
        f.write(",".join(str(r[c]) for c in cols) + "\n")
with open(f"{OUT}/bone_distance_layering_detail.json", "w") as f:
    json.dump({"method": ("Euclidean distance from the declared attachment "
                          "location (owning-body frame, neutral pose) to the "
                          "nearest point of the Bone_Mesh_Plots "
                          "Open_Sim_Bone_Geometry point cloud; pelvis points "
                          "take the nearer of Pelvis_R and Sacrum. Clouds are "
                          "sparse surface samples, so these distances carry "
                          "cloud-spacing granularity and are used as a "
                          "layer-ordering metric, not a clearance tolerance."),
               "cloud_point_counts": {k: int(v.shape[0]) for k, v in cloud_pts.items()},
               "rows": detail}, f, indent=1)

# frame sanity: per cloud, mean NN distance of attachments mapped to it
frame_check = {}
for r in rows:
    key = (r["owning_body"], r["surface_cloud"])
    frame_check.setdefault(key, []).append(r["bone_distance_mm"])
print("== frame sanity (body, cloud) -> attachment NN distances mm:")
for k, v in sorted(frame_check.items()):
    print("   ", k, "n=%d mean=%.1f max=%.1f" % (len(v), np.mean(v), max(v)))

# --- 2. attention items ----------------------------------------------------
attn = {}

# (a) vasti
vasti = {}
for tag, doc in (("robotbody", rb), ("simbody", sb)):
    m = {}
    for nm in ("vas_med_r", "vas_int_r", "vas_lat_r"):
        rt = doc["routes"][nm]
        m[nm] = {p["name"]: {"body": p["body"], "loc": p.get("location_m")}
                 for p in rt["points"]}
        mv = [pt for pt in rt["poses"]["neutral"]["points"].values()
              if pt["type_declared"] == "MovingPathPoint"]
        m[nm]["insertion_at_neutral_m"] = mv[0]["location_m"]
        m[nm]["insertion_decl_type"] = mv[0]["type_declared"]
        m[nm]["insertion_body"] = mv[0]["body"]
        fnx = [p for p in rt["points"] if p["type"] == "MovingPathPoint"][0]
        m[nm]["insertion_fn_types"] = [fnx.get(k + "_location_fn", {}).get("type")
                                       for k in ("x", "y", "z")]
    vasti[tag] = m
# seed preference check
pref = [a for a in amap["actuators"] if a["id"] == 11][0]["robot_seed_preference"]
attn["vasti"] = {
    "actuator_id": 11,
    "map_seed_preference": pref,
    "winner": winners["11"],
    "winner_reason": ("first preference entry resolving to a well-formed spec "
                      "(>=2 path points); vas_med_r resolves, so it wins. The "
                      "map's own decision note says vas_med_r carries the "
                      "patella-tracking route (AGENTS 2026-09-10)."),
    "robotbody_points": vasti["robotbody"],
    "simbody_points": vasti["simbody"],
    "insertion_representation": ("MovingPathPoint on tibia_r (quadriceps "
                                 "insertion modeled as a moving point in the "
                                 "tibia frame per Delp 1990; no patella body "
                                 "exists in gait2392). Function-evaluated per "
                                 "pose; verified maxErrorMm 0.0 at all six "
                                 "poses."),
    "patellar_routing": ("femur-frame ConditionalPathPoints (vas_med_r-P3 "
                         "range -150..-69.3 deg, vas_med_r-P4 -150..-102 deg; "
                         "vas_int_r-P3 same style in the stock model) carry "
                         "the deep knee-flexion routing; they activate only "
                         "past -69.3 deg knee flexion, matching the computed "
                         "path at knee -120 deg (n_active 3 -> 5)."),
    "insertion_drift_over_sweep_m": {
        "neutral": vasti["robotbody"]["vas_med_r"]["insertion_at_neutral_m"],
        "knee_minus120": rb["routes"]["vas_med_r"]["poses"]["knee_minus120"]["points"]["vas_med_r-P5"]["location_m"],
    },
}

# (b) TFL
tfl = {}
for tag, doc in (("robotbody", rb), ("simbody", sb)):
    rt = doc["routes"]["tfl_r"]
    tfl[tag] = [{"name": p["name"], "body": p["body"], "loc_m": p.get("location_m")}
                for p in rt["points"]]
    tfl[tag + "_n_points"] = len(rt["points"])
p2rb = [p for p in tfl["robotbody"] if p["name"] == "tfl_r-P2"][0]["loc_m"]
p3rb = [p for p in tfl["robotbody"] if p["name"] == "tfl_r-P3"][0]["loc_m"]
p2sb = [p for p in tfl["simbody"] if p["name"] == "tfl_r-P2"][0]["loc_m"]
p3sb = [p for p in tfl["simbody"] if p["name"] == "tfl_r-P3"][0]["loc_m"]
def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))
attn["tfl"] = {
    "actuator_id": 7,
    "robotbody_points": tfl["robotbody"], "simbody_points": tfl["simbody"],
    "femur_frame_P2P3_delta_robotbody_vs_stock_mm": round(dist(p2rb, p2sb) * 1000, 2),
    "P3_delta_mm": round(dist(p3rb, p3sb) * 1000, 2),
    "P2_robotbody_lateral_z_mm": round(p2rb[2] * 1000, 1),
    "P3_robotbody_lateral_z_mm": round(p3rb[2] * 1000, 1),
    "P2_stock_lateral_z_mm": round(p2sb[2] * 1000, 1),
    "P3_stock_lateral_z_mm": round(p3sb[2] * 1000, 1),
    "note": ("femur_r frame at neutral is aligned with ground (hip angles 0), "
             "so +z is lateral for the right leg. The prior render's excess "
             "lateral excursion is checked against these frame coordinates; "
             "the optimizer hand-off uses exactly these body-frame values."),
}

# (c) foot routes and joint transforms
foot_names = ["flex_dig_r", "flex_hal_r", "ext_dig_r", "ext_hal_r",
              "soleus_r", "tib_post_r", "tib_ant_r", "per_brev_r", "per_long_r",
              "per_tert_r", "med_gas_r", "lat_gas_r"]
foot = {}
for nm in foot_names:
    rt = rb["routes"][nm]
    foot[nm] = {"bodies_in_order": [p["body"] for p in rt["points"]],
                "n_points": len(rt["points"])}
attn["foot"] = {
    "actuator_ids": [12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23],
    "joint_map_to_legacy_names": {
        "CalcnA (master's ankle joint)": "ankle_r / ankle_angle_r: tibia_r -> talus_r",
        "calcnSub (master's subtalar joint)": "subtalar_r / subtalar_angle_r: talus_r -> calcn_r",
        "MTP": "mtp_r / mtp_angle_r: calcn_r -> toes_r",
    },
    "neutral_transforms_tibia_talus_calcn_toes": {
        "talus_in_ground": rb["bodyTransformsInGround"]["neutral"]["talus_r"],
        "calcn_in_ground": rb["bodyTransformsInGround"]["neutral"]["calcn_r"],
        "toes_in_ground": rb["bodyTransformsInGround"]["neutral"]["toes_r"],
        "tibia_in_ground": rb["bodyTransformsInGround"]["neutral"]["tibia_r"],
    },
    "routes": foot,
    "no_wrap_objects": True,
    "note": ("All foot routes are plain PathPoint chains across "
             "tibia->talus->calcn->toes; verified maxErrorMm 0.0 at all six "
             "poses including knee sweep; ankle/subtalar/MTP stay neutral in "
             "these poses and their full transform chains are in the JSON "
             "(body_chains + bodyTransformsInGround per pose)."),
}

# (d) erector spinae
erc = {}
for tag, doc in (("robotbody", rb), ("simbody", sb)):
    rt = doc["routes"]["ercspn_r"]
    erc[tag] = [{"name": p["name"], "body": p["body"], "loc_m": p.get("location_m")}
                for p in rt["points"]]
erc["P1_delta_robotbody_vs_stock_mm"] = round(dist(
    [p for p in erc["robotbody"] if p["name"] == "ercspn_r-P1"][0]["loc_m"],
    [p for p in erc["simbody"] if p["name"] == "ercspn_r-P1"][0]["loc_m"]) * 1000, 2)
attn["erector_spinae"] = {
    "actuator_id": 1,
    "robotbody_route": erc["robotbody"],
    "stock_route": erc["simbody"],
    "P1_offset_mm": erc["P1_delta_robotbody_vs_stock_mm"],
    "seed_selected": ("stock gait2392_simbody ercspn_r two-point route: P1 "
                      "pelvis (-0.14, 0.0439, 0.0436) m, P2 torso "
                      "(-0.055, 0.11, 0.0241) m, expressed in the robot "
                      "model's pelvis/torso frames."),
    "seed_reason": ("The directive requires initialization from the original "
                    "OpenSim coordinates and forbids preserving the manually "
                    "wrapped robotbody loop as a transmission topology. The "
                    "robotbody route is a 9-point zigzag loop (torso-frame y "
                    "alternating 0.171/0.178/0.027/0.027/0.175/0.182/0.048 m) "
                    "that predates the formal multi-parallel multi-sheave "
                    "scheme; its pelvis P1 also differs from the stock P1 by "
                    f"{erc['P1_delta_robotbody_vs_stock_mm']} mm. The stock "
                    "2-point anatomical route is therefore the seed; the loop "
                    "coordinates remain documented in extraction_robotbody.json "
                    "for reference but must not seed the transmission."),
}

with open(f"{OUT}/attention_items.json", "w") as f:
    json.dump(attn, f, indent=1)
print("attention_items.json written")
print("layering rows:", len(rows))
