"""Compare ActiveForceLengthCurve.calcValue against the printed CSV at
exact CSV nodes, and show the CSV file head to see its real columns."""
import os

import opensim as osim

SCRATCH = os.path.join(r"D:\GitHub\Bipedal_Robot\tmp\functional_routing_20261103",
                       "targets_v2")
curve = osim.ActiveForceLengthCurve()
csv_path = os.path.join(SCRATCH, "ActiveForceLengthCurve.csv")
with open(csv_path, encoding="utf-8") as fh:
    lines = fh.readlines()
print("n lines:", len(lines))
for l in lines[:6]:
    print("HEAD:", repr(l))
print("TAIL:", repr(lines[-1]))

xs, ys = [], []
for line in lines:
    p = line.strip().split(",")
    if len(p) < 2:
        continue
    try:
        xs.append(float(p[0])); ys.append(float(p[1]))
    except ValueError:
        pass
print("first 3 nodes:", xs[:3], ys[:3])
worst = 0.0
for x, y in zip(xs, ys):
    v = curve.calcValue(osim.Vector(1, x))
    worst = max(worst, abs(v - y))
print("max |calcValue - csv| over %d nodes: %.3e" % (len(xs), worst))
# spot values
for q in (1.084, 1.086126, 1.088):
    print("x=%.6f calcValue=%.9f" % (q, curve.calcValue(osim.Vector(1, q))))
