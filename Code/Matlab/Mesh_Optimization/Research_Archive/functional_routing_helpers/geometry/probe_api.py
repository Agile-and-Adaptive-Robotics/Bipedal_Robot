"""Probe the OpenSim 4.4.1 Python API methods needed for geometry extraction."""
import opensim as osim
import math

m = osim.Model("D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim")
s = m.initSystem()

mus = m.getMuscles().get("vas_med_r")
gp = mus.getGeometryPath()
print("has getCurrentPathPoints:", hasattr(gp, "getCurrentPathPoints"))
cps = gp.getCurrentPathPoints(s)
print("computed pts:", cps.getSize())
for i in range(cps.getSize()):
    p = cps.get(i)
    print("  ", p.getName(), p.getBodyName(), tuple(round(v, 6) for v in p.getLocation(s)))

# moving point function evaluation
pps = gp.getPathPointSet()
for i in range(pps.getSize()):
    p = pps.get(i)
    if isinstance(p, osim.MovingPathPoint):
        fx = p.getXFunction()
        print("moving fn:", type(fx).__name__)
        kn = m.getCoordinateSet().get("knee_angle_r")
        kn.setValue(s, math.radians(-60), True)
        m.realizePosition(s)
        v = osim.Vector(1)
        v[0] = kn.getValue(s)
        print("  knee val:", kn.getValue(s), "xloc:", fx.calcValue(v), "yloc:", p.getYFunction().calcValue(v), "zloc:", p.getZFunction().calcValue(v))
        print("  computed loc at same state:", tuple(p.getLocation(s)))

# conditional activeness
cond = None
for i in range(pps.getSize()):
    p = pps.get(i)
    if isinstance(p, osim.ConditionalPathPoint):
        cond = p
        break
if cond is not None:
    print("has isActive:", hasattr(cond, "isActive"))
    kn.setValue(s, math.radians(-60), True)
    m.realizePosition(s)
    print("  cond active at knee -60:", cond.isActive(s), "range:", cond.getRangeMin(), cond.getRangeMax(), "coord:", cond.getCoordinate().getName())

# transforms
pel = m.getBodySet().get("tibia_r")
T = pel.getTransformInGround(s)
print("transform in ground:", [round(x, 6) for x in T])
print("has getTransformInGround:", hasattr(pel, "getTransformInGround"))

# coordinate clamped check
c = m.getCoordinateSet().get("knee_angle_r")
print("knee default clamped:", c.getDefaultClamped(), "default value:", c.getDefaultValue())

# path length
print("path length:", gp.getLength(s))

# XML function types present in whole file
import xml.etree.ElementTree as ET
tree = ET.parse("D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_robotbody.osim")
root = tree.getroot()
kinds = {}
ncond = nmov = 0
for el in root.iter():
    if el.tag in ("ConditionalPathPoint",):
        ncond += 1
    if el.tag == "MovingPathPoint":
        nmov += 1
    for tag in ("x_location", "y_location", "z_location"):
        if el.tag == tag:
            for ch in el:
                kinds[ch.tag] = kinds.get(ch.tag, 0) + 1
print("ConditionalPathPoint count:", ncond, "MovingPathPoint count:", nmov)
print("location fn kinds:", kinds)
