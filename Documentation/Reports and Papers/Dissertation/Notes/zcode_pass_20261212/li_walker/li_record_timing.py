"""Step timing of Li's recorded walk, read from his own data file (no simulation).

Each foot of Li's model has two bodies with their own ground-contact channel, the foot and the toe. A foot is on
the ground while either channel reports contact. The channels hold -0.060 V when nothing touches and about
-0.056 V to -0.054 V during contact, with a 1 ms ramp between the two; contact is any value at least 0.0005 V
away from the resting value. A foot also touches briefly (5 to 31 ms) when it bounces at lift-off, so a stance
is a touching run of at least 0.1 s, and a swing runs from the last touch of one stance to the first touch of the
next; short touches inside a swing are counted and reported.

    D:\\Anaconda\\python.exe -I li_record_timing.py <DataTool txt> [output csv]
"""
import csv
import sys
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
SRC = Path(sys.argv[1])
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else None
REST, TOL, MIN_SAMPLES, MIN_STANCE = -0.060, 0.0005, 2, 0.1

raw = np.loadtxt(SRC, skiprows=1)
with open(SRC, encoding="utf-8", errors="replace") as f:
    names = f.readline().rstrip("\r\n").split("\t")
t = raw[:, 1]
dt = float(np.median(np.diff(t)))
print("file:", SRC.name)
print("rows %d, time %.4f s to %.4f s, sample step %.5f s" % (len(t), t[0], t[-1], dt))
print("columns:", ", ".join(names))


def runs(mask):
    s = np.flatnonzero(mask[1:] & ~mask[:-1]) + 1
    e = np.flatnonzero(~mask[1:] & mask[:-1]) + 1
    if mask[0]:
        s = np.r_[0, s]
    if mask[-1]:
        e = np.r_[e, len(mask)]
    k = (e - s) >= MIN_SAMPLES
    return s[k], e[k]


contact = {n: np.abs(raw[:, i] - REST) > TOL for i, n in enumerate(names) if "ground contact" in n}
print("\nsingle channels: touching runs of at least %.1f s (s)" % MIN_STANCE)
for n, m in contact.items():
    s, e = runs(m)
    d = (e - s) * dt
    print("  %-24s %s" % (n, ", ".join("%.3f" % v for v in d[d >= MIN_STANCE])))

rows, feet, on_ground = [], {}, {}
for side in ("L", "R"):
    s, e = runs(contact[side + "_foot ground contact"] | contact[side + "_toe ground contact"])
    d = (e - s) * dt
    real = np.flatnonzero(d >= MIN_STANCE)
    short = [(a, b) for a, b, v in zip(s, e, d) if v < MIN_STANCE]
    rs, re_ = s[real], e[real]
    st = d[real]
    sw = (rs[1:] - re_[:-1]) * dt                    # last touch of one stance to first touch of the next
    per = (rs[1:] - rs[:-1]) * dt                    # touchdown to touchdown
    feet[side] = dict(s=rs, e=re_, st=st, sw=sw, per=per)
    on_ground[side] = np.zeros(len(t), bool)
    for a, b in zip(rs, re_):
        on_ground[side][a:b] = True
    print("\n%s foot (foot or toe touching): %d stances of at least %.1f s; short touches: %s" % (
        side, len(rs), MIN_STANCE, ", ".join("%.3f s at %.3f s" % ((b - a) * dt, t[a]) for a, b in short)))
    print("  touchdown (s)  %s" % ", ".join("%.3f" % t[a] for a in rs))
    print("  lift-off (s)   %s" % ", ".join("%.3f" % t[b - 1] for b in re_))
    print("  stance (s)     %s" % ", ".join("%.3f" % v for v in st))
    print("  swing (s)      %s" % ", ".join("%.3f" % v for v in sw))
    print("  period (s)     %s" % ", ".join("%.3f" % v for v in per))
    print("  short touches inside each swing: %s" % (
        ", ".join("%d" % sum(1 for a, b in short if re_[i] <= a < rs[i + 1]) for i in range(len(sw)))))
    complete = [i for i in range(len(sw)) if t[rs[i]] > 1.0 and re_[i] < len(t)]   # whole, followed by a touchdown
    feet[side]["complete"] = complete
    for i in range(len(rs)):
        c = i in complete
        rows.append({"foot": side, "stance": i + 1, "touchdown_s": "%.4f" % t[rs[i]], "lift_off_s": "%.4f" % t[re_[i] - 1],
                     "stance_s": "%.4f" % st[i], "swing_s": "%.4f" % sw[i] if c else "",
                     "short_touches_in_swing": sum(1 for x, y in short if re_[i] <= x < rs[i + 1]) if c else "",
                     "step_period_s": "%.4f" % per[i] if c else ""})

for side in ("L", "R"):
    F = feet[side]
    k = F["complete"]
    st, sw, per = F["st"][k], F["sw"][k], F["per"][k]
    print("\n%s foot, stances that start after 1 s and end inside the recording: %d stances %.3f to %.3f s (mean %.3f); the swing after each %.3f to %.3f s (mean %.3f); step period %.3f to %.3f s (mean %.3f); stance over period %.3f" % (
        side, len(st), st.min(), st.max(), st.mean(), sw.min(), sw.max(), sw.mean(), per.min(), per.max(), per.mean(), st.mean() / per.mean()))

both = on_ground["L"] & on_ground["R"]
neither = ~on_ground["L"] & ~on_ground["R"]
ds, de = runs(both)
keep = t[ds] > 1.0
ds, de = ds[keep], de[keep]
dbl = (de - ds) * dt
print("\nboth feet on the ground after the first second: %d phases, %.3f to %.3f s (mean %.3f); no foot on the ground for %.3f s in all" % (
    len(ds), dbl.min(), dbl.max(), dbl.mean(), neither.sum() * dt))
for i in range(len(ds)):
    rows.append({"foot": "both", "stance": i + 1, "touchdown_s": "%.4f" % t[ds[i]], "lift_off_s": "%.4f" % t[de[i] - 1],
                 "stance_s": "%.4f" % dbl[i], "swing_s": "", "short_touches_in_swing": "", "step_period_s": ""})

if OUT:
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("\nwrote", OUT)
