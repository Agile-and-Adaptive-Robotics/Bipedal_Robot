"""List the scaled synapses that end on trunk motor cells, grouped by source family and factor.

    D:\\Anaconda\\envs\\myo\\python.exe trunk_synapses.py <trial name> [trial name ...]
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
for name in sys.argv[1:]:
    e = json.loads((HERE / name / "config.combo_edges.json").read_text(encoding="utf-8"))
    groups = defaultdict(list)
    for a, b, f in e["scaled_edges"]:
        if b.startswith(("MN_ercspn", "MN_intobl", "MN_extobl", "PF_FUNC_LUM")) or a.startswith(("Ia_ercspn", "Ia_intobl", "Ia_extobl", "II_ercspn", "Ib_ercspn")):
            groups[(a.split("_", 1)[0] + "_" if not a.startswith(("IaIN", "IBIN", "IIIN")) else a.rsplit("_", 1)[0] + "_", b.rsplit("_", 1)[0] + "_", round(f, 3))].append((a, b))
    print(f"\n{name}")
    for (fam, post, f), items in sorted(groups.items()):
        print(f"  {fam:14s} -> {post:22s} x{f:<7g} {len(items):3d} synapses, e.g. {items[0][0]} -> {items[0][1]}")
