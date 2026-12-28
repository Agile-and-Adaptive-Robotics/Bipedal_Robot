"""Decompose the verification residual per route for tib_post cell 5."""
import json
import os

import opensim as osim

REPO = r"D:\GitHub\Bipedal_Robot"
MODEL = os.path.join(REPO, "Solid_Models", "OpenSim", "Gait2392_Robotbody",
                     "gait2392_simbody.osim")
SCRATCH = os.path.join(REPO, "tmp", "functional_routing_20261103",
                       "targets_v2")
TDIR = os.path.join(REPO, "Code", "Matlab", "Mesh_Optimization",
                    "Functional_Routing_20261027", "campaign_20261103",
                    "targets_v2")
H = 1.0e-5

model = osim.Model(MODEL)
cs = model.getCoordinateSet()
names = [cs.get(i).getName() for i in range(cs.getSize())]
defaults = {n: cs.get(n).getDefaultValue() for n in names}
ranges = {n: (cs.get(n).getRangeMin(), cs.get(n).getRangeMax()) for n in names}
msl = {model.getMuscles().get(i).getName(): model.getMuscles().get(i)
       for i in range(model.getMuscles().getSize())}
curve = osim.ActiveForceLengthCurve()
xs, ys = [], []
with open(os.path.join(SCRATCH, "ActiveForceLengthCurve.csv"),
          encoding="utf-8") as fh:
    for line in fh:
        p = line.strip().split(",")
        if len(p) < 2:
            continue
        try:
            xs.append(float(p[0])); ys.append(float(p[1]))
        except ValueError:
            pass

state = model.initSystem()
gj = json.load(open(os.path.join(TDIR, "tib_post_signed_targets.json"),
                    encoding="utf-8"))
cell = gj["cells"][4]
coord = gj["primaryDof"]
for n in names:
    cs.get(n).setValue(state, defaults[n])
lo, hi = ranges[coord]
cs.get(coord).setValue(state, min(max(cell["requested_rad"], lo), hi))
model.realizeVelocity(state)

def interp_quad(x):
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    lo_i, hi_i = 0, len(xs) - 1
    while hi_i - lo_i > 1:
        mid = (lo_i + hi_i) // 2
        if xs[mid] <= x:
            lo_i = mid
        else:
            hi_i = mid
    i0 = lo_i - 1 if lo_i - 1 >= 0 else lo_i
    if i0 + 2 > len(xs) - 1:
        i0 = len(xs) - 3
    x0, x1, x2 = xs[i0], xs[i0+1], xs[i0+2]
    y0, y1, y2 = ys[i0], ys[i0+1], ys[i0+2]
    t0 = (x-x1)*(x-x2)/((x0-x1)*(x0-x2))
    t1 = (x-x0)*(x-x2)/((x1-x0)*(x1-x2))
    t2 = (x-x0)*(x-x1)/((x2-x0)*(x2-x1))
    return y0*t0 + y1*t1 + y2*t2

total_fd = 0.0
for mn in gj["stockMuscles"]:
    m = msl[mn]
    c = cs.get(coord)
    c.setValue(state, c.getValue(state) + H)
    model.realizePosition(state)
    lp = m.getLength(state)
    c.setValue(state, c.getValue(state) - 2*H)
    model.realizePosition(state)
    lm = m.getLength(state)
    c.setValue(state, c.getValue(state) + H)
    model.realizeVelocity(state)
    r_fd = -(lp - lm) / (2*H)
    r_ex = m.computeMomentArm(state, cs.get(coord))
    L = m.getLength(state)
    tsl = m.getTendonSlackLength()
    lof = m.getOptimalFiberLength()
    fmax = m.getMaxIsometricForce()
    nce = (L - tsl) / lof
    fl_ex = curve.calcValue(osim.Vector(1, nce))
    fl_csv = interp_quad(nce)
    t_ex = fmax*fl_ex*r_ex
    t_mixed1 = fmax*fl_ex*r_fd     # FD arm route only
    t_mixed2 = fmax*fl_csv*r_ex    # CSV fl route only
    total_fd += t_mixed1
    print("%-10s nce=%.6f fl_ex=%.9f fl_csv=%.9f dfl=%+.3e "
          "r_ex=%+.9f r_fd=%+.9f dr=%+.3e | tau_ex=%+.6f tau_fdarm=%+.6f "
          "tau_csvfl=%+.6f" % (mn, nce, fl_ex, fl_csv, fl_csv-fl_ex,
                               r_ex, r_fd, r_fd-r_ex, t_ex, t_mixed1,
                               t_mixed2))
print("stored=%.9f  sum(tau_fdarm)=%.9f  diff=%.3e"
      % (cell["tau_target_Nm"], total_fd,
         abs(cell["tau_target_Nm"]-total_fd)))
