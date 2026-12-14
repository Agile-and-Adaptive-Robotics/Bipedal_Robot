"""Stage-4 trials down a fore-aft tether ladder, with the trunk held and the legs reaching forward.

    D:\\Anaconda\\envs\\myo\\python.exe to_tether1.py

Writes tether1.json, a spec for launch.py. Every trial: stage-4 configuration of the base replay, designed timing,
in-air sensory gains of air2_063 kept off the trunk pathways, trunk-pitch rule at full drive (cap 1.0), lift under the
torso as in stage 4 (35 % of body weight). Only the fore-aft tether changes: its spring (N per m) and its damper
(N per m per s). The stage-4 values are a 1500 N per m spring and a 2000 N per m per s damper.
  g4t_s1500_d2000   stage-4 tether (reference)
  g4t_s1500_d200    spring unchanged, damper a tenth
  g4t_s1500_d20     spring unchanged, damper a hundredth
  g4t_s150_d2000    spring a tenth, damper unchanged
  g4t_s150_d20      spring a tenth, damper a hundredth
  g4t_s15_d20       both soft (the setting at which the recorded human gait travels)
  g4t_s500_d20      spring a third, damper a hundredth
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
exp = {k: a63[k] for k in ("edge_scale", "leg_edges", "own_rhythm") if k in a63}
exp.update(scale_skip=SKIP, sagittal_posture=dict(base, cap=1.0))
LADDER = [("g4t_s1500_d2000", 1500., 2000.), ("g4t_s1500_d200", 1500., 200.), ("g4t_s1500_d20", 1500., 20.),
          ("g4t_s150_d2000", 150., 2000.), ("g4t_s150_d20", 150., 20.), ("g4t_s15_d20", 15., 20.), ("g4t_s500_d20", 500., 20.)]
spec = [dict(name=name, source=S4, exp=exp, rig=dict(harness=k, tether_damping=c)) for name, k, c in LADDER]
out = HERE / "tether1.json"
out.write_text(json.dumps(spec, indent=1), encoding="utf-8")
print(out, len(spec), "trials:", [s["name"] for s in spec])
