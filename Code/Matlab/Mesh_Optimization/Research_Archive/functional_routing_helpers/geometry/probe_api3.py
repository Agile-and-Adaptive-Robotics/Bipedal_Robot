"""Probe 3: computed path point objects with names, activeness, transforms."""
import opensim as osim
import math

m = osim.Model("D:/GitHub/Bipedal_Robot/Solid_Models/OpenSim/Gait2392_Robotbody/gait2392_simbody.osim")
s = m.initSystem()

mus = m.getMuscles().get("vas_med_r")
gp = mus.getGeometryPath()
pps = gp.getPathPointSet()
kn = m.getCoordinateSet().get("knee_angle_r")

for knee_deg in (-60.0, 0.0, -120.0):
    kn.setValue(s, math.radians(knee_deg), True)
    m.realizePosition(s)
    cur = gp.getCurrentPath(s)
    print(f"== knee {knee_deg}: computed path size {cur.getSize()}")
    for i in range(cur.getSize()):
        p = cur.get(i)
        print("   computed:", p.getName(), p.getBodyName(), tuple(round(p.getLocation(s)[k], 6) for k in range(3)))
    for i in range(pps.getSize()):
        p = pps.get(i)
        if isinstance(p, osim.MovingPathPoint):
            v = osim.Vector(1); v[0] = kn.getValue(s)
            mine = (p.getXFunction().calcValue(v), p.getYFunction().calcValue(v), p.getZFunction().calcValue(v))
            print("   my eval  :", p.getName(), p.getBodyName(), tuple(round(x, 6) for x in mine),
                  "opensim:", tuple(round(p.getLocation(s)[k], 6) for k in range(3)))
        if isinstance(p, osim.ConditionalPathPoint):
            print("   cond:", p.getName(), "active:", p.isActive(s), "range_deg:",
                  (round(math.degrees(p.getRangeMin()), 2), round(math.degrees(p.getRangeMax()), 2)))

tib = m.getBodySet().get("tibia_r")
T = tib.getTransformInGround(s)
print("tibia R:", [[round(T.R().get(i, j), 6) for j in range(3)] for i in range(3)], "p:", [round(T.p().get(i), 6) for i in range(3)])
# ground-frame cross check for P5
kn.setValue(s, math.radians(-60), True)
m.realizePosition(s)
cur = gp.getCurrentPath(s)
p5 = cur.get(cur.getSize() - 1)
loc = p5.getLocation(s)
gf = T * loc
print("P5 ground via transform:", tuple(round(gf[i], 6) for i in range(3)))
