"""Recorded trunk-muscle torques and lumbar angles from a trial's assistance record.

    D:\\Anaconda\\python.exe trunk_torque_record.py <trial name> [trial name ...]
"""
import sys
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
for name in sys.argv[1:]:
    a = np.load(str(HERE / name / "config.assistance.npz"), allow_pickle=False)
    cols = [str(c) for c in a["columns"]]
    s = a["samples"]
    print(f"\n{name}: {len(s)} samples; columns {cols}")
    for c in cols:
        v = s[:, cols.index(c)]
        print(f"  {c:22s} min {np.nanmin(v):9.2f} max {np.nanmax(v):9.2f} | " + " ".join(f"{np.mean(v[i:i + 200]):8.2f}" for i in range(500, min(len(v), 2100), 200)))
