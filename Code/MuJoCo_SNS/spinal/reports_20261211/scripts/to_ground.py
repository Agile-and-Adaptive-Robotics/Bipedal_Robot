"""Carry an in-air coupled trial (designed timing plus sensory gains) onto the ground stages and down the harness ladder.

    D:\\Anaconda\\envs\\myo\\python.exe to_ground.py <air trial name> <tag>

Writes <tag>.json, a spec for launch.py. Every trial takes the stage configuration of the replay of that stage and adds
the design keys of the air trial (edge_scale, leg_edges, own_rhythm). Stage 3 is standing, stage 4 supported stepping.
The ladder cuts the lift under the torso in steps, then softens the fore-aft tether, then removes the vertical spring,
then softens the lateral spring.
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
air = json.loads((HERE / "runs" / sys.argv[1] / "config.json").read_text(encoding="utf-8"))
tag = sys.argv[2]
design = {k: air["experiment"][k] for k in ("edge_scale", "leg_edges", "own_rhythm") if k in air["experiment"]}
s3 = json.loads((HERE / "runs" / "rp_s3" / "config.json").read_text(encoding="utf-8"))
lift = float(s3.get("support_fraction", 0.35))
spec = [dict(name=f"g3_{tag}", source=str(HERE / "runs" / "rp_s3" / "config.json"), exp=design),
        dict(name=f"g4_{tag}", source=str(HERE / "runs" / "rp_s4" / "config.json"), exp=design)]
for i, f in enumerate((.57, .29, 0.)):
    spec.append(dict(name=f"g4_{tag}_lift{round(100 * f)}", source=str(HERE / "runs" / "rp_s4" / "config.json"), exp=design,
                     set=dict(support_fraction=round(lift * f, 4))))
spec.append(dict(name=f"g4_{tag}_softtether", source=str(HERE / "runs" / "rp_s4" / "config.json"), exp=design, set=dict(support_fraction=0.),
                 rig=dict(harness=15., tether_damping=20.)))
spec.append(dict(name=f"g4_{tag}_nolift", source=str(HERE / "runs" / "rp_s4" / "config.json"), exp=design, set=dict(support_fraction=0.),
                 rig=dict(harness=15., tether_damping=20., vertical_stiffness=0., vertical_damping=0.)))
spec.append(dict(name=f"g4_{tag}_softlateral", source=str(HERE / "runs" / "rp_s4" / "config.json"), exp=design, set=dict(support_fraction=0.),
                 rig=dict(harness=15., tether_damping=20., vertical_stiffness=0., vertical_damping=0., lateral_stiffness=2000., lateral_damping=20.)))
out = HERE / f"{tag}.json"
out.write_text(json.dumps(spec, indent=1), encoding="utf-8")
print(out, len(spec), "trials:", [s["name"] for s in spec])
