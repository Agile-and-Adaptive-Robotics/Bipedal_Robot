"""Stage-4 trials for the record: trunk tilt targets, then the lift taken off.

    D:\\Anaconda\\envs\\myo\\python.exe to_record1.py

Writes record1.json, a spec for launch.py. Every trial: stage-4 configuration of the base replay, designed timing,
in-air sensory gains of air2_063 kept off the trunk pathways, trunk-pitch rule at full drive, fore-aft tether at a
500 N per m spring and a 20 N per m per s damper (the setting at which the model travelled farthest with the trunk held).
  g4r_t6, g4r_t8, g4r_t10   trunk-angle target of the trunk-pitch rule at -6, -8, and -10 deg (the earlier trials held -12)
  g4r_t8_lift20, g4r_t8_lift10, g4r_t8_lift0   target -8 deg; lift under the torso at 20 %, 10 %, and 0 of body weight
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
SKIP = ["ercspn", "intobl", "extobl", "trunk_ext", "trunk_flex"]
S4 = str(HERE / "runs" / "rp_s4" / "config.json")
base = json.loads((HERE / "runs" / "rp_s4" / "config.json").read_text(encoding="utf-8"))["experiment"]["sagittal_posture"]
a63 = json.loads((HERE / "runs" / "air2_063" / "config.json").read_text(encoding="utf-8"))["experiment"]
design = {k: a63[k] for k in ("edge_scale", "leg_edges", "own_rhythm") if k in a63}
RIG = dict(harness=500., tether_damping=20.)
spec = []
for t in (6., 8., 10.):
    spec.append(dict(name=f"g4r_t{int(t)}", source=S4, exp=dict(design, scale_skip=SKIP, sagittal_posture=dict(base, cap=1.0, target_deg=-t)), rig=RIG))
for name, f in (("g4r_t8_lift20", .20), ("g4r_t8_lift10", .10), ("g4r_t8_lift0", 0.)):
    spec.append(dict(name=name, source=S4, exp=dict(design, scale_skip=SKIP, sagittal_posture=dict(base, cap=1.0, target_deg=-8.)), rig=RIG, set=dict(support_fraction=f)))
out = HERE / "record1.json"
out.write_text(json.dumps(spec, indent=1), encoding="utf-8")
print(out, len(spec), "trials:", [s["name"] for s in spec])
