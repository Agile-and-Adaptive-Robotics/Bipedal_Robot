"""Stage-4 trials that separate the leg design from the in-air sensory gains as the cause of the trunk fold.

    D:\\Anaconda\\envs\\myo\\python.exe to_trunk2.py

Writes trunk2.json, a spec for launch.py. Four trials, all on the stage-4 configuration of the base replay:
  g4_legonly       designed timing and the in-air gains of air2_047, with the gains kept off every pathway that
                   contains a trunk muscle (the trunk's synapses stay at their built values)
  g4_legonly63     the same with the in-air gains of air2_063
  g4_basegains     base network, only the sensory part of the in-air gains of air2_047, everywhere
  g4_designbuilt   designed timing only, every sensory synapse at its built value
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
SENSORY = ("HUNT_AF_", "IBEXC_", "IBIN_", "IIIN_", "IIX_", "II_", "IaIN_", "Ia_", "Ib_", "PT_")
SKIP = ["ercspn", "intobl", "extobl", "trunk_ext", "trunk_flex"]
S4 = str(HERE / "runs" / "rp_s4" / "config.json")


def design(name):
    e = json.loads((HERE / "runs" / name / "config.json").read_text(encoding="utf-8"))["experiment"]
    return {k: e[k] for k in ("edge_scale", "leg_edges", "own_rhythm") if k in e}


a47, a63 = design("air2_047"), design("air2_063")
sensory = [x for x in a47["edge_scale"] if x[0] in SENSORY]
spec = [dict(name="g4_legonly", source=S4, exp=dict(a47, scale_skip=SKIP)),
        dict(name="g4_legonly63", source=S4, exp=dict(a63, scale_skip=SKIP)),
        dict(name="g4_basegains", source=S4, exp=dict(edge_scale=sensory)),
        dict(name="g4_designbuilt", source=S4, exp=dict(edge_scale=[x for x in a47["edge_scale"] if x[0] not in SENSORY],
                                                       leg_edges=a47["leg_edges"], own_rhythm=a47["own_rhythm"]))]
out = HERE / "trunk2.json"
out.write_text(json.dumps(spec, indent=1), encoding="utf-8")
print(out, len(spec), "trials:", [s["name"] for s in spec], "| sensory entries", len(sensory))
