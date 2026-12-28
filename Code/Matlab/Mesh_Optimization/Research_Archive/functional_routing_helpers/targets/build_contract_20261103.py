"""Build target_contract_20261103.json (corrected 27-group target contract).

Inputs (all verified earlier in this ask):
  - screen_crosscheck_20261103.json  (OpenSim path-length recompute + Fmax math + CSV cross-check)
  - actuator_map_27.json             (group membership, primary dofs)
  - stock_model_muscles.json         (stock MIF census)

Run: D:/Anaconda/envs/myo/python.exe -I <script>
"""
import json
import math

TMP = r"D:\GitHub\Bipedal_Robot\tmp\functional_routing_20261103\targets"
MAP = r"D:\GitHub\Bipedal_Robot\Code\Matlab\Mesh_Optimization\Routing27_v2\actuator_map_27.json"
CONTRACT = (r"D:\GitHub\Bipedal_Robot\Code\Matlab\Mesh_Optimization\Functional_Routing_20261027"
            r"\targets_20261103\target_contract.json")

with open(TMP + r"\screen_crosscheck_20261103.json", "r", encoding="utf-8") as fh:
    xc = {r["id"]: r for r in json.load(fh)["rows"]}
with open(MAP, "r", encoding="utf-8") as fh:
    amap = json.load(fh)

act = {a["id"]: a for a in amap["actuators"]}

# Group short names of record (actuator-map order).
NAMES = {
    1: "ercspn", 2: "intobl", 3: "extobl", 4: "bifemlh", 5: "semimem", 6: "sar",
    7: "tfl", 8: "rect_fem", 9: "grac", 10: "bifemsh", 11: "vas_int", 12: "soleus",
    13: "med_gas", 14: "lat_gas", 15: "tib_post", 16: "tib_ant", 17: "per_brev",
    18: "per_long", 19: "per_tert", 20: "flex_dig", 21: "flex_hal", 22: "ext_dig",
    23: "ext_hal", 24: "glut_max3", 25: "add_mag3", 26: "iliacus", 27: "psoas",
}
REGIONS = {
    1: "trunk/deep hip", 2: "trunk/deep hip", 3: "trunk/deep hip",
    26: "trunk/deep hip", 27: "trunk/deep hip",
    4: "thigh", 5: "thigh", 6: "thigh", 7: "thigh", 8: "thigh", 9: "thigh",
    10: "thigh", 11: "thigh", 24: "thigh", 25: "thigh",
    12: "lower leg", 13: "lower leg", 14: "lower leg", 15: "lower leg",
    16: "lower leg", 17: "lower leg", 18: "lower leg", 19: "lower leg",
    20: "lower leg", 21: "lower leg", 22: "lower leg", 23: "lower leg",
}

# Handoff-correction targetDef text (verbatim requirements), keyed by group id.
CORRECTIONS = {
    11: ("Replaces the combined knee-extension torque of vas_med_r + vas_lat_r + vas_int_r "
         "(stock gait2392_simbody routes). Target curve = elementwise SIGNED torque sum of the "
         "three constituents at each same pose (never the sum of separate per-muscle peaks; "
         "handoff Coarse-force-screen note). Expect several parallel 20 mm BPAs. Explore a "
         "cam-assisted transmission with terminal attachment at the patellar-tendon attachment "
         "on the tibia, or inferior to it within bounded surface patches; cam profile, pivot, "
         "cable contact, bracket, and insertion location are optimization variables. Do not use "
         "the current renderer's excessively anterior point as ground truth (handoff item 3)."),
    5:  ("Targets the summed SIGNED torques of semimem_r + semiten_r at each same configuration "
         "on their stock routes (handoff item 4); target curve = elementwise signed sum at each "
         "shared pose, not the sum of separate per-muscle peak torques."),
    25: ("Combined adductor group target: add_mag1_r + add_mag2_r + add_mag3_r + add_long_r + "
         "add_brev_r, summed as signed torques at each shared configuration (hip_adduction_r "
         "primary per actuator_map_27 id 25). Legacy alias add_mag3 is preserved as this group's "
         "name of record. Adductor census of gait2392_simbody.osim (92 muscles, this ask): "
         "exactly these five adductor-named muscles exist on the right side; no other muscle "
         "literally named as an adductor is present, so extraAdductors=[] and no independently "
         "assigned group is pulled in (handoff item 5)."),
    24: ("Aggregate gluteal target retained as baseline (handoff item 6): glut_max1_r..glut_max3_r "
         "+ glut_med1_r..glut_med3_r + glut_min1_r..glut_min3_r (nine compartments), signed torque "
         "sum at each shared configuration, hip_flexion_r primary per actuator_map_27 id 24. The "
         "exploratory 3-actuator compartment split (one actuator per max/med/min compartment) is "
         "NOT part of this contract; see glutealConsequence."),
    26: ("iliacus_r alone is this actuator's target muscle (stock route). Topology ruling "
         "(handoff item 7): psoas terminates onto iliacus, and both contribute to hip flexion as "
         "a shared attachment/load-transfer topology. No fictitious direct bone insertion is "
         "created for psoas, no serial force multiplier is applied, and iliacus force is not "
         "counted twice: each actuator keeps its own force contribution and the reactions at "
         "their junction are traced explicitly."),
    27: ("psoas_r alone is this actuator's target muscle (stock route). Topology ruling (handoff "
         "item 7): psoas terminates onto iliacus, and both contribute to hip flexion as a shared "
         "attachment/load-transfer topology. This group must NOT be given a fictitious direct "
         "bone insertion for psoas and must NOT use a serial force multiplier; iliacus force is "
         "not counted twice. Retain psoas's own force contribution and trace the reactions at "
         "the psoas-iliacus junction."),
}


def target_def(gid):
    a = act[gid]
    if gid in CORRECTIONS:
        return CORRECTIONS[gid]
    members = a["human_group"]
    mtxt = " + ".join(members)
    base = (f"Targets {mtxt} on their stock gait2392_simbody routes "
            f"(meet-or-beat {a['primary_dof']} torque; secondary dofs recorded as info curves, "
            f"not part of the objective per actuator_map_27 id {gid}).")
    if len(members) > 1:
        base += " Multi-muscle target: sum SIGNED torques at each shared pose, never sum separate peaks."
    return base


def sizing(gid):
    r = xc[gid]
    mif = r["stock_group_mif_N"]
    L = r["csv_coarse_Lmax_m"]
    f10 = r["csv_Fmax10_at_csv_len"]
    f20 = r["csv_Fmax20_at_csv_len"]
    half = 0.5 * f10
    members = r["dofs"]
    longest = max(r["per_muscle_lmax_m"], key=r["per_muscle_lmax_m"].get)
    Lbound = ("L0 is the 5-point-per-relevant-coordinate sampled longest path (grid: knee swept "
              "0..-120 deg; other relevant coordinates per actuator_map_27 rom_table_deg), a "
              "SAMPLED LOWER BOUND on the true longest path, and is re-derived from the robot's "
              "feasible geometry during optimization.")
    if r["ten_mm_pass_ask_formula"]:
        return (f"Seed 1x nominal 10 mm BPA. Resting-length seed L0={L:.4f} m = longest sampled "
                f"constituent path ({longest}; sampled over {members}). Screen PASS (handoff item "
                f"1): MIF {mif:.0f} N < 0.5*Fmax10(L0) = {half:.1f} N (Fmax10={f10:.1f} N). "
                f"INITIAL seed only, not optimized; cam and tackle effects excluded. {Lbound}")
    n_ask = r["n20_ask_ceilMIFoverFmax20"]
    n_alt = r["n20_csv_halfFmax"]
    alt = (f"The located bpa_force_screen.csv reports {n_alt}x under its half-Fmax20 convention "
           f"(n = ceil(MIF/(0.5*Fmax20)) = ceil({mif:.0f}/{f20/2:.1f})); that alternative is "
           f"recorded here but NOT adopted (this contract follows the corrected prompt's "
           f"ceil(MIF/Fmax20) formula).")
    return (f"Seed {n_ask}x nominal 20 mm BPA, count = ceil(MIF/Fmax20(L0)) = "
            f"ceil({mif:.0f}/{f20:.1f}). Resting-length seed L0={L:.4f} m = longest sampled "
            f"constituent path ({longest}; sampled over {members}). 10 mm screen FAILS: MIF "
            f"{mif:.0f} N >= 0.5*Fmax10(L0) = {half:.1f} N (Fmax10={f10:.1f} N, Fmax20={f20:.1f} "
            f"N). {alt} INITIAL estimate only, NOT an optimized count; cam and tackle effects "
            f"excluded (e.g., vas_int's 4x becomes larger only if a cam/tackle redesign raises "
            f"per-BPA effective stroke/force - that is re-solved in the campaign, not here). "
            f"{Lbound}")


groups = []
for gid in sorted(act):
    a = act[gid]
    r = xc[gid]
    mif = r["stock_group_mif_N"]
    groups.append({
        "group": NAMES[gid],
        "map_id": gid,
        "master_name": a["master_name"],
        "region": REGIONS[gid],
        "stockMuscles": a["human_group"],
        "primaryDof": a["primary_dof"],
        "targetDef": target_def(gid),
        "mifN": mif,
        "sizing": sizing(gid),
        "sizing_data": {
            "L0_seed_m": r["csv_coarse_Lmax_m"],
            "L0_recomputed_this_ask_m": r["recomputed_Lmax_m"],
            "L0_grid_delta_m": r["Lmax_delta_m"],
            "Fmax10_at_L0_N": r["csv_Fmax10_at_csv_len"],
            "Fmax20_at_L0_N": r["csv_Fmax20_at_L0_N"] if "csv_Fmax20_at_L0_N" in r else r["csv_Fmax20_at_csv_len"],
            "ten_mm_screen_pass": r["ten_mm_pass_ask_formula"],
            "n20_ceil_MIF_over_Fmax20": r["n20_ask_ceilMIFoverFmax20"],
            "n20_csv_half_Fmax20_alternative": r["n20_csv_halfFmax"],
            "per_muscle_Lmax_m": r["per_muscle_lmax_m"],
            "master_actuator_mif_N_reference_only": r["map_master_mif_N"],
        },
    })

layer_order = {
    "basis": ("Starts from MASTER_DIRECTIVE_20261103.md item 5 provisional order. One documented "
              "adjustment, grounded in handoff item 7 (not a layering-table result): psoas (27) "
              "and iliacus (26) are solved as ONE coupled junction pair at the head of the "
              "trunk/deep-hip region because they share an attachment/load-transfer junction. "
              "The geometry extraction's layering table was NOT available on easteregg2 on "
              "2026-11-03 (searched Functional_Routing_20261027/, tmp/functional_routing_20261103/, "
              "and Neuromechanical_Models/AH001_Simscape_Repair/packaging/), so NO bone-distance "
              "adjustments from that table could be applied; see unresolved[0]."),
    "rule": ("The deepest layer optimizes against bone; every later group treats ALL earlier "
             "layers' occupied envelopes as hard obstacles. After the first full pass, run "
             "coordinated refinement so an early poor choice cannot permanently block later "
             "muscles (master item 5)."),
    "trunk/deep hip": {
        "order": [27, 26, 1, 2, 3],
        "notes": ("psoas(27)+iliacus(26) coupled junction pair first; then erector spinae (1); "
                  "internal oblique (2) BEFORE external oblique (3) per the provisional order."),
    },
    "thigh": {
        "order": [11, 10, 25, 5, 4, 8, 9, 6, 7, 24],
        "notes": ("vas_int/combined vasti (11) and biceps femoris short head (10) first (deep, "
                  "before superficial crossing groups); then adductor group (25), semimem (5), "
                  "biceps femoris long head (4), rectus femoris (8), gracilis (9), sartorius (6), "
                  "TFL (7); gluteal replacement group (24) last, as its local corridors permit."),
    },
    "lower leg": {
        "order": [15, 20, 21, 17, 18, 12, 13, 14, 16, 22, 23, 19],
        "notes": ("Posterior deep corridor first: tib_post (15), flex_dig (20), flex_hal (21). "
                  "Lateral corridor: per_brev (17) BEFORE per_long (18). Superficial posterior: "
                  "soleus (12) before med_gas (13)/lat_gas (14). Anterior corridor: tib_ant (16), "
                  "ext_dig (22), ext_hal (23), per_tert (19) placed in their appropriate "
                  "anterior/lateral corridors; corridor separation makes some cross-corridor "
                  "pairs order-independent - resolve with the (missing) layering table."),
    },
}

centerline = (
    "No attachment point may cross the pelvis-frame centerline z=0 (HARDWARE_AND_ZCODE_HANDOFF.md "
    "item 8, verbatim requirement). Side ownership is assigned from the seed/model (right side, "
    "per actuator_map_27 'one_side': the right side is optimized and the left is its mirror). "
    "Every candidate attachment point AND mechanical mount anchor is transformed into the pelvis "
    "frame at every evaluated pose, and sideSign*z_pelvis >= 0 is enforced as a hard constraint. "
    "Sign flips and absolute coordinates are forbidden after optimization. Any seed lying on the "
    "centerline is resolved explicitly before search; it may never switch sides during optimization."
)

xi_source = (
    "Xi0-Xi3 only; Xi4 is WAIVED (handoff item 9). Sources read 2026-11-03: "
    "(a) Code/Matlab/Mesh_Optimization/buildKneeFlexorContext20mm.m lines 178-202: pick=77 from "
    "minimizeFlxPin10_results_20260908_2brkt_2trans_noT3.mat filtered_results with xCols=[4 5 6] "
    "-> Xi0=3.94 mm, Xi1=3.998e4 N/m, Xi2=1.473e4 N/m; Xi3 taken from the extensor flxr77 front "
    "row 32 (lines 188-190). (b) Code/Matlab/Mesh_Optimization/buildKneeExtContext20mm.m lines "
    "162-183: pick=32 from minimizeExt10mmX3_results_20260920_flxr77.mat with xCols=[5 6 7 8], "
    "Xi1/Xi2 LOCKED to the flexor row-77 pair. (c) Verified this ask in MATLAB against the mats "
    "of record: minimizeFlxPin10_results.mat row 77 (xCols 4/5/6) = Xi0=0.00393737 m, "
    "Xi1=39978.7 N/m, Xi2=14733.8 N/m; minimizeExt10mmX3_results.mat row 32 (xCols 5/6/7/8) = "
    "Xi0=-0.00637802 m, Xi1=39978.7 N/m, Xi2=14733.8 N/m, Xi3=0.158289; lock-check flexor "
    "Xi1/Xi2 == extensor Xi1/Xi2 = TRUE (one shared pair across flexor and extensor, advisor "
    "requirement). These encode the dissertation Appendix C conventions: Xi0 = bracket "
    "offset/compliance length scale; Xi1/Xi2 = effective system-stiffness parameters (NOT "
    "literal bracket beam stiffness - AGENTS.md 2026-09-07 semantics), with the evaluator's "
    "mixed two-bracket convention (insertion/tibia bracket one-rotation pitch-only K=[X1,X2,X1], "
    "origin/hip bracket two-rotation K2=[X1,X1,X2], since 2026-09-13); Xi3 = wrapping-loss "
    "factor (dimensionless, flexor carry 0.158289). Xi1 direction assignment per bracket "
    "follows the configuration-dependent anisotropic table in Chapter 30/Appendix C; no fifth "
    "factor is invented or renamed."
)

limits = {
    "contraction": {
        "10mm": {"max_contraction_pct": 16.5, "Lmin": "0.835*L0"},
        "20mm": {"max_contraction_pct": 24.0, "Lmin": "0.76*L0"},
        "note": ("Handoff item 2. No universal 25% contraction limit; flag extrapolation outside "
                 "the experimental force-contraction domain."),
    },
    "diameter_endpoints": {
        "20mm": {"resting_mm": 20.0, "fully_contracted_mm": 38.0},
        "10mm": ("Resting diameter 10 mm; inflated/fully-contracted diameter must come from the "
                 "10 mm sleeve's OWN calibration. NEVER apply the 20 mm diameter law to a 10 mm "
                 "sleeve (handoff item 2). The 10 mm calibration was not located in this ask - "
                 "unresolved[3]."),
        "note": ("Fully inflated 20 mm Festo BPA diameter used for clearance geometry in the "
                 "context builders is 38.5 mm (buildKneeExtContext20mm.m 'geo.bpaRadius = "
                 "0.0385/2'); the 38 mm endpoint above is the handoff's calibrated endpoint."),
    },
    "restingLength": "Resting length excludes end fittings; packaging includes both fittings (master item 2).",
    "offAxisTorquePenalty": ("NONE (handoff item 9 / master item 8). Secondary crossed-DOF torques "
                             "are recorded for inspection only and are never penalized, including "
                             "inherited terms disguised as another regularizer. Structural mount "
                             "reactions still matter for sizing and compliance; they are not "
                             "off-axis torque penalties."),
    "bpaBpaOverlap": ("SOFT penalty (handoff item 9): BPA-BPA interference is a penalty, not a "
                      "universal hard clearance constraint. Compute overlap from pose-dependent "
                      "inflated envelopes, evaluate only physically simultaneous configurations, "
                      "and report overlap depth and extent."),
    "footOccupancy": ("No BPA body, end fitting, or tackle block may occupy the foot (handoff "
                      "item 9 / master item 6). Tendons may route through and terminate on the "
                      "foot."),
    "tendonSpanPlaceholders": {
        "minFootTendonSpan_m": None,
        "minFootTendonSpan_note": ("PLACEHOLDER - implementer computes from geometry: minimum "
                                   "tendon/Bowden length for every foot-actuating route, from the "
                                   "required ankle-to-insertion routing and hardware clearance "
                                   "over the full ankle/subtalar/MTP motion range (master item 6). "
                                   "No arbitrary token tendon length that lets a sleeve extend "
                                   "onto the foot."),
        "minKneeTendonSpan_m": None,
        "minKneeTendonSpan_note": ("PLACEHOLDER - implementer computes from geometry: minimum "
                                   "artificial-tendon/Bowden span needed across the knee over the "
                                   "robot knee range 0 to -120 deg (no hyperextension), packaging "
                                   "brackets, housing stops, ferrules, cable exits, articulation, "
                                   "and minimum bend radius through the sweep (master items 2 and "
                                   "6). For long knee-crossing actuators consider pinned proximal "
                                   "and distal BPA sections with the central crossing carried by "
                                   "tendon/Bowden; initialize equal halves and parameterize any "
                                   "optimized split."),
    },
    "rom": "Robot knee range 0 to -120 deg, no hyperextension; other coordinates per actuator_map_27 rom_table_deg.",
}

unresolved = [
    "Geometry extraction's layering table (bone distances) was not available on easteregg2 on "
    "2026-11-03 (searched Functional_Routing_20261027/, tmp/functional_routing_20261103/, "
    "Neuromechanical_Models/AH001_Simscape_Repair/packaging/). layerOrder therefore carries the "
    "master item 5 provisional order plus the handoff-item-7 psoas/iliacus junction adjustment "
    "only; apply the bone-distance adjustments when the table lands.",
    "BPA-count convention conflict, documented not resolved: this contract uses the corrected "
    "prompt's n20 = ceil(MIF/Fmax20(L0)) (e.g., vas_int 4x, soleus 3x, glut_max3 4x), while the "
    "located bpa_force_screen.csv used n = ceil(MIF/(0.5*Fmax20)) (e.g., vas_int 8x, soleus 6x, "
    "glut_max3 8x). Both values are recorded per group in sizing_data. Counts are INITIAL "
    "estimates either way; cam and tackle effects are excluded.",
    "L0 seeds are sampled lower bounds: coarse_Lmax comes from a 5-point-per-relevant-coordinate "
    "grid; a fresh product-grid recomputation this ask (opensim 4.4.1, gait2392_simbody.osim) "
    "matched the CSV within 0.05 mm on 20/27 groups and differed by up to 20.1 mm (gracilis, "
    "0.4934 vs 0.5134 m) on 7 groups - a grid-convention difference (product grid over ROM "
    "endpoints vs the CSV's sampling), with no change to any 10 mm screen outcome. Final resting "
    "lengths must be re-derived from the robot's feasible geometry.",
    "Missing 10 mm calibration: handoff item 2 requires the 10 mm sleeve's inflated diameter from "
    "its own calibration; no 10 mm diameter-contraction calibration file was located in this ask. "
    "The four 10 mm seeds (sar, grac, per_tert, ext_hal) cannot size their inflated envelopes "
    "until it is supplied.",
    "Hardware families S/M/L and Bowden references are dimensional candidates only "
    "(HARDWARE_AND_ZCODE_HANDOFF.md); sheave capacity convention, cable fatigue/bend limits, "
    "termination ratings, housing compression, and ferrule/stop geometry remain open per handoff "
    "'Open items' - no load ratings are assumed by this contract.",
]

contract = {
    "contract": "functional_routing_targets_27_corrected",
    "created": "2026-11-03",
    "author": "Target builder workflow (corrected target contract; handoff items 1-9 supersede the master's all-20-mm prompt)",
    "machine": "easteregg2",
    "sources": {
        "stock_human_model": "Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim",
        "actuator_map": "Code/Matlab/Mesh_Optimization/Routing27_v2/actuator_map_27.json",
        "force_screen_csv": "Neuromechanical_Models/AH001_Simscape_Repair/packaging/hardware/bpa_force_screen.csv",
        "force_screen_provenance": "Neuromechanical_Models/AH001_Simscape_Repair/packaging/hardware/force_screen_provenance.json",
        "fmax_law": "Code/Matlab/Functions/maxBPAforce.m (620 kPa)",
        "handoff": "Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/HARDWARE_AND_ZCODE_HANDOFF.md items 1-10",
        "master_directive": "Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/MASTER_DIRECTIVE_20261103.md (item 8 superseded context)",
        "xi_builders": [
            "Code/Matlab/Mesh_Optimization/buildKneeFlexorContext20mm.m (pick 77)",
            "Code/Matlab/Mesh_Optimization/buildKneeExtContext20mm.m (pick 32)",
        ],
        "xi_mats_of_record": [
            "Testing_Data/2022_02_Festo/minimizeFlxPin10_results.mat (row 77)",
            "Testing_Data/2022_02_Festo/minimizeExt10mmX3_results.mat (row 32)",
        ],
        "verification_artifacts": [
            "tmp/functional_routing_20261103/targets/stock_model_muscles.json",
            "tmp/functional_routing_20261103/targets/screen_crosscheck_20261103.json",
            "tmp/functional_routing_20261103/targets/verify_xi_picks_20261103.m",
            "tmp/functional_routing_20261103/targets/crosscheck_screen_20261103.py",
        ],
    },
    "glutealConsequence": (
        "The exploratory 3-actuator gluteal compartment split would replace one target group with "
        "three, changing the campaign from 27 groups to 29. It is NOT approved by this contract "
        "(handoff item 6); the aggregate nine-compartment glut_max3 target (4867 N stock group "
        "MIF) remains the baseline. Adopting the split later would require a new, explicit "
        "approval and a re-derivation of the layer schedule and group count downstream."
    ),
    "layerOrder": layer_order,
    "centerlineConstraint": centerline,
    "xiSource": xi_source,
    "limits": limits,
    "groups": groups,
    "unresolved": unresolved,
}

with open(CONTRACT, "w", encoding="utf-8") as fh:
    json.dump(contract, fh, indent=2)

print("groups written:", len(groups))
assert len(groups) == 27
assert sum(1 for g in groups if g["mifN"] > 0) == 27
names = [g["group"] for g in groups]
assert len(set(names)) == 27
print("contract written:", CONTRACT)
print("10mm seeds:", [g["group"] for g in groups if g["sizing_data"]["ten_mm_screen_pass"]])
print("20mm seeds:", [(g["group"], g["sizing_data"]["n20_ceil_MIF_over_Fmax20"],
                       g["sizing_data"]["n20_csv_half_Fmax20_alternative"])
                      for g in groups if not g["sizing_data"]["ten_mm_screen_pass"]])
