"""Extract muscle census from the STOCK human model gait2392_simbody.osim.

Outputs JSON with every muscle's name and max_isometric_force, plus a census of
muscles whose names contain 'add' / 'glut' / 'vas' / 'semimem' / 'semiten' to
answer the extraAdductors question from the corrected contract prompt.

Run with -I (isolated): D:/Anaconda/envs/myo/python.exe -I <script>
"""
import json
import sys
import xml.etree.ElementTree as ET

MODEL = r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\gait2392_simbody.osim"
OUT = r"D:\GitHub\Bipedal_Robot\tmp\functional_routing_20261103\targets\stock_model_muscles.json"

tree = ET.parse(MODEL)
root = tree.getroot()

muscles = []
for mus in root.iter("Thelen2003Muscle"):
    name = mus.get("name")
    f = mus.find("max_isometric_force")
    muscles.append({
        "name": name,
        "max_isometric_force_N": float(f.text) if f is not None and f.text else None,
    })
for mus in root.iter("Millard2012EquilibriumMuscle"):
    name = mus.get("name")
    f = mus.find("max_isometric_force")
    muscles.append({
        "name": name,
        "max_isometric_force_N": float(f.text) if f is not None and f.text else None,
    })

muscles.sort(key=lambda m: m["name"])
print("total muscles:", len(muscles))

interesting = {
    "adductor_named": [m for m in muscles if "add" in m["name"].lower()],
    "glut": [m for m in muscles if "glut" in m["name"].lower()],
    "vas": [m for m in muscles if m["name"].lower().startswith("vas")],
    "semi": [m for m in muscles if "semi" in m["name"].lower()],
    "psoas_iliacus": [m for m in muscles if "psoas" in m["name"].lower() or "ilia" in m["name"].lower()],
}

for key, lst in interesting.items():
    print("\n==", key, f"({len(lst)})")
    for m in lst:
        print(f"  {m['name']}: {m['max_isometric_force_N']}")

groups = {
    "semimem": ["semimem_r", "semiten_r"],
    "vasti": ["vas_int_r", "vas_lat_r", "vas_med_r"],
    "adductors": ["add_mag1_r", "add_mag2_r", "add_mag3_r", "add_long_r", "add_brev_r"],
    "glutes9": [f"glut_max{i}_r" for i in (1, 2, 3)] + [f"glut_med{i}_r" for i in (1, 2, 3)] + [f"glut_min{i}_r" for i in (1, 2, 3)],
}
byname = {m["name"]: m["max_isometric_force_N"] for m in muscles}
print("\n== group sums (stock model MIF) ==")
for gname, members in groups.items():
    total = sum(byname[m] for m in members if m in byname)
    missing = [m for m in members if m not in byname]
    print(f"  {gname}: {total:.1f} N  missing={missing}")

with open(OUT, "w", encoding="utf-8") as fh:
    json.dump({"model": MODEL, "muscles": muscles}, fh, indent=2)
print("\nwrote", OUT)
