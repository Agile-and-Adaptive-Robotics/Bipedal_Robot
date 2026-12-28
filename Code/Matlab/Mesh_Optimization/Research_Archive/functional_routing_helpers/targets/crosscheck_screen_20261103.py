"""Cross-check bpa_force_screen.csv against the stock model and maxBPAforce math.

1. OpenSim API: recompute each group's longest sampled constituent path length
   on a 5-point-per-relevant-coordinate grid (knee swept 0..-120 deg per the
   handoff), using the actuator_map_27 rom ranges for the other coordinates.
2. Pure math: recompute Fmax10/Fmax20 (maxBPAforce.m formulas, 620 kPa) at the
   CSV coarse_Lmax and compare against the CSV columns.
3. Apply the seed-sizing heuristic both ways (ask's ceil(MIF/Fmax20) and the
   CSV's half-Fmax20 count convention) and report both.

Run: D:/Anaconda/envs/myo/python.exe -I <script>
"""
import csv
import json
import math

import opensim as osim

MODEL = r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\gait2392_simbody.osim"
MAP = r"D:\GitHub\Bipedal_Robot\Code\Matlab\Mesh_Optimization\Routing27_v2\actuator_map_27.json"
SCREEN = r"D:\GitHub\Bipedal_Robot\Neuromechanical_Models\AH001_Simscape_Repair\packaging\hardware\bpa_force_screen.csv"
OUT = r"D:\GitHub\Bipedal_Robot\tmp\functional_routing_20261103\targets\screen_crosscheck_20261103.json"

ROM_DEG = {
    "hip_flexion_r": (-15.0, 110.0),
    "hip_adduction_r": (-45.0, 20.0),
    "hip_rotation_r": (-45.0, 40.0),
    "knee_angle_r": (0.0, -120.0),   # handoff: knee 0 to -120 deg (flexion negative)
    "ankle_angle_r": (-50.0, 20.0),
    "subtalar_angle_r": (-25.0, 35.0),
    "mtp_angle_r": (-40.0, 40.0),
    "lumbar_extension": (-20.0, 15.0),
    "lumbar_bending": (-15.0, 15.0),
    "lumbar_rotation": (-15.0, 15.0),
}

GROUPS = {
    1:  ["ercspn_r"],
    2:  ["intobl_r"],
    3:  ["extobl_r"],
    4:  ["bifemlh_r"],
    5:  ["semimem_r", "semiten_r"],
    6:  ["sar_r"],
    7:  ["tfl_r"],
    8:  ["rect_fem_r"],
    9:  ["grac_r"],
    10: ["bifemsh_r"],
    11: ["vas_int_r", "vas_lat_r", "vas_med_r"],
    12: ["soleus_r"],
    13: ["med_gas_r"],
    14: ["lat_gas_r"],
    15: ["tib_post_r"],
    16: ["tib_ant_r"],
    17: ["per_brev_r"],
    18: ["per_long_r"],
    19: ["per_tert_r"],
    20: ["flex_dig_r"],
    21: ["flex_hal_r"],
    22: ["ext_dig_r"],
    23: ["ext_hal_r"],
    24: ["glut_max1_r", "glut_max2_r", "glut_max3_r", "glut_med1_r", "glut_med2_r",
         "glut_med3_r", "glut_min1_r", "glut_min2_r", "glut_min3_r"],
    25: ["add_mag1_r", "add_mag2_r", "add_mag3_r", "add_long_r", "add_brev_r"],
    26: ["iliacus_r"],
    27: ["psoas_r"],
}
# Relevant coordinates per group: the CSV's sampled_dofs column, restated.
DOFS = {
    1:  ["lumbar_extension", "lumbar_bending", "lumbar_rotation"],
    2:  ["lumbar_extension", "lumbar_bending"],
    3:  ["lumbar_extension", "lumbar_bending"],
    4:  ["knee_angle_r", "hip_flexion_r"],
    5:  ["knee_angle_r", "hip_flexion_r"],
    6:  ["knee_angle_r", "hip_flexion_r"],
    7:  ["knee_angle_r", "hip_flexion_r", "hip_adduction_r"],
    8:  ["knee_angle_r", "hip_flexion_r"],
    9:  ["knee_angle_r", "hip_flexion_r"],
    10: ["knee_angle_r"],
    11: ["knee_angle_r"],
    12: ["ankle_angle_r"],
    13: ["ankle_angle_r", "knee_angle_r"],
    14: ["ankle_angle_r", "knee_angle_r"],
    15: ["subtalar_angle_r", "ankle_angle_r"],
    16: ["ankle_angle_r", "subtalar_angle_r"],
    17: ["subtalar_angle_r", "ankle_angle_r"],
    18: ["subtalar_angle_r", "ankle_angle_r"],
    19: ["subtalar_angle_r", "ankle_angle_r"],
    20: ["mtp_angle_r", "ankle_angle_r", "subtalar_angle_r"],
    21: ["mtp_angle_r", "ankle_angle_r", "subtalar_angle_r"],
    22: ["mtp_angle_r", "ankle_angle_r", "subtalar_angle_r"],
    23: ["mtp_angle_r", "ankle_angle_r", "subtalar_angle_r"],
    24: ["hip_flexion_r", "hip_adduction_r", "hip_rotation_r"],
    25: ["hip_adduction_r", "hip_flexion_r"],
    26: ["hip_flexion_r"],
    27: ["hip_flexion_r"],
}


def fmax_bpa(length_m, dia, pressure_kpa=620.0):
    """maxBPAforce.m formulas (Code/Matlab/Functions/maxBPAforce.m)."""
    x = length_m
    y = pressure_kpa
    if dia == 10:
        a1, a2 = 0.4895, 0.03068
    elif dia == 20:
        a1, a2 = 1.4877, 0.0248
    else:
        raise ValueError(dia)
    return y * (a1 * math.atan(a2 * (x - 0.0075) * y))


def grid_points(dofs):
    """5 points per relevant coordinate; returns list of {coord: value_rad}."""
    grids = {}
    model = model_global
    cs = model.getCoordinateSet()
    for dof in dofs:
        lo_deg, hi_deg = ROM_DEG[dof]
        coord = cs.get(dof)
        model_lo_deg = math.degrees(coord.getRangeMin())
        model_hi_deg = math.degrees(coord.getRangeMax())
        lo = max(lo_deg, model_lo_deg)
        hi = min(hi_deg, model_hi_deg)
        grids[dof] = [math.radians(v) for v in [lo + (hi - lo) * k / 4.0 for k in range(5)]]
    combos = [{}]
    for dof, vals in grids.items():
        combos = [dict(c, **{dof: v}) for c in combos for v in vals]
    return combos


model_global = osim.Model(MODEL)
state = model_global.initSystem()
muscle_set = model_global.getMuscles()

results = {}
for gid, members in GROUPS.items():
    poses = grid_points(DOFS[gid])
    per_muscle_lmax = {}
    for name in members:
        mus = muscle_set.get(name)
        lmax = 0.0
        for pose in poses:
            for dof, val in pose.items():
                model_global.getCoordinateSet().get(dof).setValue(state, val, True)
            l = mus.getLength(state)
            if l > lmax:
                lmax = l
        per_muscle_lmax[name] = lmax
    group_lmax = max(per_muscle_lmax.values())
    results[gid] = {
        "members": members,
        "recomputed_lmax_m": group_lmax,
        "per_muscle_lmax_m": per_muscle_lmax,
        "n_poses": len(poses),
        "dofs": DOFS[gid],
    }
    print(f"id {gid}: Lmax={group_lmax:.6f} m  ({len(poses)} poses, {len(members)} muscle(s))")

# ---- CSV comparison + Fmax math + sizing conventions ----
with open(SCREEN, "r", encoding="utf-8") as fh:
    rows = {int(r["id"]): r for r in csv.DictReader(fh)}

with open(MAP, "r", encoding="utf-8") as fh:
    map_json = json.load(fh)
master_mif = {a["id"]: a["master_mif_n"] for a in map_json["actuators"]}

# mifN of record = stock-model group sum (ask requirement), from the census JSON.
with open(r"D:\GitHub\Bipedal_Robot\tmp\functional_routing_20261103\targets\stock_model_muscles.json",
          "r", encoding="utf-8") as fh:
    census = {m["name"]: m["max_isometric_force_N"] for m in json.load(fh)["muscles"]}
group_mif = {gid: sum(census[m] for m in members) for gid, members in GROUPS.items()}

comparison = []
for gid in sorted(GROUPS):
    csv_row = rows[str(gid)] if str(gid) in rows else rows[gid]
    csv_lmax = float(csv_row["coarse_Lmax_m"])
    csv_mif = float(csv_row["mif_N"])
    rec = results[gid]
    dl = rec["recomputed_lmax_m"] - csv_lmax

    # Fmax math at the CSV coarse length AND at my recomputed length
    f10_csv_len = fmax_bpa(csv_lmax, 10)
    f20_csv_len = fmax_bpa(csv_lmax, 20)
    f10_rec_len = fmax_bpa(rec["recomputed_lmax_m"], 10)
    f20_rec_len = fmax_bpa(rec["recomputed_lmax_m"], 20)

    mif = group_mif[gid]
    half_f10_csv_len = 0.5 * f10_csv_len
    ten_pass_ask = mif < half_f10_csv_len
    csv_ten_pass = csv_row["ten_mm_screen_pass"].strip().lower() == "true"

    n20_ask = max(1, math.ceil(mif / f20_csv_len))          # ask's formula
    n20_csv = max(1, math.ceil(mif / (0.5 * f20_csv_len)))  # CSV half-Fmax convention
    csv_n20 = int(csv_row["initial_n20_half_Fmax"])

    comparison.append({
        "id": gid,
        "stock_group_mif_N": mif,
        "map_master_mif_N": master_mif[gid],
        "csv_mif_N": csv_mif,
        "mif_match": abs(mif - csv_mif) < 0.5,
        "csv_coarse_Lmax_m": csv_lmax,
        "recomputed_Lmax_m": rec["recomputed_lmax_m"],
        "Lmax_delta_m": dl,
        "csv_Fmax10_at_csv_len": float(csv_row["Fmax10_N"]),
        "math_Fmax10_at_csv_len": f10_csv_len,
        "Fmax10_match": abs(f10_csv_len - float(csv_row["Fmax10_N"])) < 0.01,
        "csv_Fmax20_at_csv_len": float(csv_row["Fmax20_N"]),
        "math_Fmax20_at_csv_len": f20_csv_len,
        "Fmax20_match": abs(f20_csv_len - float(csv_row["Fmax20_N"])) < 0.01,
        "ten_mm_pass_ask_formula": ten_pass_ask,
        "ten_mm_pass_csv": csv_ten_pass,
        "ten_mm_pass_agree": ten_pass_ask == csv_ten_pass,
        "n20_ask_ceilMIFoverFmax20": n20_ask,
        "n20_csv_halfFmax": n20_csv,
        "csv_n20_column": csv_n20,
        "n20_agree_csv": n20_csv == csv_n20,
        "dofs": rec["dofs"],
        "per_muscle_lmax_m": rec["per_muscle_lmax_m"],
    })
    flag = "" if (abs(mif - csv_mif) < 0.5 and abs(f10_csv_len - float(csv_row["Fmax10_N"])) < 0.01
                  and abs(f20_csv_len - float(csv_row["Fmax20_N"])) < 0.01
                  and n20_csv == csv_n20 and csv_ten_pass == ten_pass_ask) else "  <-- CHECK"
    print(f"id {gid}: MIF {mif:.0f} dL={dl:+.5f} m  Fmax10 d={f10_csv_len - float(csv_row['Fmax10_N']):+.2f}  "
          f"Fmax20 d={f20_csv_len - float(csv_row['Fmax20_N']):+.2f}  "
          f"n10pass={ten_pass_ask}/{csv_ten_pass}  n20 ask={n20_ask} csv={n20_csv} col={csv_n20}{flag}")

mism = [c for c in comparison if not (c["mif_match"] and c["Fmax10_match"] and c["Fmax20_match"]
                                      and c["ten_mm_pass_agree"] and c["n20_agree_csv"])]
print("\nrows with any mismatch vs CSV conventions:", [c["id"] for c in mism] or "none")

with open(OUT, "w", encoding="utf-8") as fh:
    json.dump({"grid": "5 points per relevant coordinate; knee swept 0..-120 deg; "
                        "other coordinates from actuator_map_27 rom_table_deg clamped to model ranges",
               "model": MODEL, "rows": comparison}, fh, indent=2)
print("wrote", OUT)
