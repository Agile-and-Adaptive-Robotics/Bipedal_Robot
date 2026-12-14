"""Time the isolated deafferented circuit: build, settle, and 1000 steps."""
import sys, time
sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
from compile_network import *  # noqa: F401,F403,E402
import numpy as np
t0 = time.time()
n, m, d = build(contra_fraction=.5, stage=1, hip_input=0.)
print("build s", round(time.time() - t0, 2), "cells", len(n.idx) if hasattr(n.idx, "__len__") else "?", flush=True)
c = n.compiled
u = n.make_inputs()
u[n.ports["DRIVE"]] = 2.5
for ph in ("F", "E"):
    for side in ("l", "r"):
        u[n.ports[f"HUNT_INIT_{ph}_{side}"]] = 1.2
t1 = time.time()
for k in range(1000):
    c.forward(u)
print("1000 steps s", round(time.time() - t1, 2), flush=True)
names = list(n.idx.keys()) if hasattr(n.idx, "keys") else list(n.idx)
mn = [x for x in names if x.startswith("MN_") and x.endswith("_r")]
print("MN right", len(mn), mn[:60])
aff = [x for x in names if any(k in x for k in ("Ia", "II", "Ib", "AFF", "SPINDLE", "HEE", "TOE", "CONTACT"))]
print("afferent-like", len(aff), aff[:40])
