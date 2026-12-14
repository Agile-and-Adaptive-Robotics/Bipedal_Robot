"""Which designed synapses touch trunk cells, trunk pattern cells, or shared cells?

    D:\\Anaconda\\envs\\myo\\python.exe edges_check.py <trial name> [trial name ...]
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
TRUNK = ("MN_ercspn", "MN_intobl", "MN_extobl", "PF_FUNC_LUM", "InE_", "InF_", "RG_")
for name in sys.argv[1:]:
    e = json.loads((HERE / name / "config.combo_edges.json").read_text(encoding="utf-8"))
    cfg = json.loads((HERE / name / "config.json").read_text(encoding="utf-8"))
    exp = cfg.get("experiment", {})
    print(f"\n{name}: {len(e['leg_edges'])} new leg synapses, {len(e['scaled_edges'])} scaled synapses")
    print("  own_rhythm prefixes:", sorted({x[0] for x in exp.get("own_rhythm", [])}))
    print("  zero_ports:", exp.get("zero_ports"))
    for key in ("leg_edges", "scaled_edges"):
        hits = [x for x in e[key] if any(str(t) in str(x[1]) for t in TRUNK) or any(str(t) in str(x[0]) for t in TRUNK[:3])]
        print(f"  {key} touching trunk or rhythm cells: {len(hits)}")
        for x in hits[:40]:
            print("    ", x)
    posts = {}
    for x in e["scaled_edges"]:
        posts[x[1].rsplit("_", 1)[0]] = posts.get(x[1].rsplit("_", 1)[0], 0) + 1
    print("  scaled synapse destination families:", dict(sorted(posts.items(), key=lambda kv: -kv[1])[:60]))
