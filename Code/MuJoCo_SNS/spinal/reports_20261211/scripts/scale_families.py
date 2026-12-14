"""Which source families does an in-air trial scale, and with what factor?

    D:\\Anaconda\\envs\\myo\\python.exe scale_families.py <trial name> [trial name ...]
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
for name in sys.argv[1:]:
    e = json.loads((HERE / name / "config.json").read_text(encoding="utf-8"))["experiment"]
    fam = defaultdict(list)
    for x in e.get("edge_scale", []):
        fam[x[0]].append(x[2])
    print(f"\n{name}: {len(e.get('edge_scale', []))} entries, keys {sorted(e)}")
    for k, v in sorted(fam.items()):
        print(f"  {k:22s} {len(v):3d} entries, factors {sorted(set(round(float(f), 4) for f in v))}")
