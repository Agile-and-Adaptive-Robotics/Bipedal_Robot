"""Print a trial configuration's non-empty top-level keys, compactly.

    D:\\Anaconda\\python.exe cfg_keys.py <trial name> [trial name ...]
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
for name in sys.argv[1:]:
    c = json.loads((HERE / name / "config.json").read_text(encoding="utf-8"))
    print(f"\n{name}")
    for k in sorted(c):
        v = c[k]
        if k == "experiment":
            continue
        s = json.dumps(v)
        print(f"  {k}: {s[:300]}")
    e = c.get("experiment", {})
    print("  experiment keys:", ", ".join(sorted(e)))
    for k in ("balance", "rig", "air_axis_feedback", "hip_out", "bend_out", "rotation_out", "geometry_fsa"):
        if k in e:
            print(f"  experiment.{k}: {json.dumps(e[k])[:600]}")
