"""Probe 2: per-point stateful location/isActive and ground polyline."""
import opensim as osim
import math

m = osim.Model("D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim")
s = m.initSystem()

mus = m.getMuscles().get("vas_med_r")
gp = mus.getGeometryPath()
cur = gp.getCurrentPath(s)
print("getCurrentPath type:", type(cur).__name__, "size:", cur.getSize() if hasattr(cur, "getSize") else "?")
for i in range(cur.getSize()):
    v = cur.get(i)
    print("  vertex", i, (round(v[0], 6), round(v[1], 6), round(v[2], 6)))

pps = gp.getPathPointSet()
kn = m.getCoordinateSet().get("knee_angle_r")
kn.setValue(s, math.radians(-60), True)
m.realizePosition(s)
print("after knee -60:")
cur = gp.getCurrentPath(s)
print("path verts:", cur.getSize())
for i in range(pps.getSize()):
    p = pps.get(i)
    line = [" ", p.getName(), p.getBodyName(), "loc=", str(tuple(round(v, 6) for v in p.getLocation(s)))]
    if isinstance(p, osim.ConditionalPathPoint):
        line.append("active=" + str(p.isActive(s)))
    print(*line)

# ground transform of tibia to cross-check vertex of moving point
tib = m.getBodySet().get("tibia_r")
T = tib.getTransformInGround(s)
print("tibia T:", [round(x, 6) for x in T])

# SimTK transform -> numpy style access
R = T.R(); t = T.p()
print("R:", [[round(T.R().get(i, j), 6) for j in range(3)] for i in range(3)])
print("p:", [round(T.p().get(i), 6) for i in range(3)])

# cond isActive beyond both branches
kn.setValue(s, 0.0, True)
m.realizePosition(s)
for i in range(pps.getSize()):
    p = pps.get(i)
    if isinstance(p, osim.ConditionalPathPoint):
        print(p.getName(), "active@0:", p.isActive(s), "range:", (p.getRangeMin(), p.getRangeMax()))
print("path verts @0:", gp.getCurrentPath(s).getSize())
