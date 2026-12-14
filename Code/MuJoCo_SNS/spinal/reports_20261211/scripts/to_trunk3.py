"""Stage-4 trials with the trunk-pitch rule opened up.

    D:\\Anaconda\\envs\\myo\\python.exe to_trunk3.py

Writes trunk3.json, a spec for launch.py. All trials: stage-4 configuration of the base replay, designed timing, in-air
sensory gains. The trunk's fore-aft joint has no passive support; the inherited trunk-pitch rule (a proportional and
derivative law on the trunk angle driving the six trunk-muscle inputs) holds it with its command capped at 0.5.
  g4_lo63          gains of air2_063 kept off the trunk pathways, rule unchanged (cap 0.5)
  g4_lo            gains of air2_047 kept off the trunk pathways, rule unchanged
  g4_cap1           air2_063 gains off the trunk pathways, cap 1.0
  g4_cap1_all       air2_063 gains everywhere, cap 1.0
  g4_cap1_fast      air2_063 gains off the trunk pathways, cap 1.0, kp 30, kd 2.0
  g4_cap1_obl01     air2_063 gains off the trunk pathways, cap 1.0, oblique share 0.1
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
SKIP = ["ercspn", "intobl", "extobl", "trunk_ext", "trunk_flex"]
S4 = str(HERE / "runs" / "rp_s4" / "config.json")
base = json.loads((HERE / "runs" / "rp_s4" / "config.json").read_text(encoding="utf-8"))["experiment"]["sagittal_posture"]


def design(name):
    e = json.loads((HERE / "runs" / name / "config.json").read_text(encoding="utf-8"))["experiment"]
    return {k: e[k] for k in ("edge_scale", "leg_edges", "own_rhythm") if k in e}


def rule(**changes):
    return dict(base, **changes)


a47, a63 = design("air2_047"), design("air2_063")
spec = [dict(name="g4_lo63", source=S4, exp=dict(a63, scale_skip=SKIP)),
        dict(name="g4_lo", source=S4, exp=dict(a47, scale_skip=SKIP)),
        dict(name="g4_cap1", source=S4, exp=dict(a63, scale_skip=SKIP, sagittal_posture=rule(cap=1.0))),
        dict(name="g4_cap1_all", source=S4, exp=dict(a63, sagittal_posture=rule(cap=1.0))),
        dict(name="g4_cap1_fast", source=S4, exp=dict(a63, scale_skip=SKIP, sagittal_posture=rule(cap=1.0, kp=30., kd=2.0))),
        dict(name="g4_cap1_obl01", source=S4, exp=dict(a63, scale_skip=SKIP, sagittal_posture=rule(cap=1.0, oblique=.1)))]
out = HERE / "trunk3.json"
out.write_text(json.dumps(spec, indent=1), encoding="utf-8")
print(out, len(spec), "trials:", [s["name"] for s in spec])
