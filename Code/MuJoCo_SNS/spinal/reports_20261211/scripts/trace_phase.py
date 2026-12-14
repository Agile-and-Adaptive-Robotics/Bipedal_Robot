"""When each recorded cell fires in the step cycle, and when the feet land and leave.

    D:\\Anaconda\\envs\\myo\\python.exe trace_phase.py <trial prefix> [filter]

Phase 0 is the onset of the right extensor rhythm cell (RG_E_r); 100 is its next onset. For each recorded cell the
table gives the phase of its onset and of its peak, its range in mV, and the spread of the peak over cycles.
Feet: phases of landing and lift-off, and the vasti and hip-flexor activation at landing.
"""
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
prefix = Path(sys.argv[1])
flt = sys.argv[2] if len(sys.argv) > 2 else ""
_mj = mujoco.MjModel.from_xml_path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml")
act_names = [_mj.actuator(k).name for k in range(_mj.nu)]
z = np.load(str(prefix) + ".neurons.npz", allow_pickle=False)
t, V, cells = z["t"].astype(float), z["voltage"].astype(float), [str(x) for x in z["cells"]]
asis = np.load(str(prefix) + ".assistance.npz", allow_pickle=False)
cols = list(asis["columns"])
S = asis["samples"]
ta = S[:, cols.index("t")]
lo, hi = 5., 13.
al = np.load(str(prefix) + ".aligned.npz", allow_pickle=False)
import mujoco
acts = None


def up(v, thr):
    return np.flatnonzero((v[:-1] <= thr) & (v[1:] > thr)) + 1


def down(v, thr):
    return np.flatnonzero((v[:-1] > thr) & (v[1:] <= thr)) + 1


i = cells.index("RG_E_r")
rg = V[:, i]
ref = up(rg, .5 * (rg.max() + rg.min()))
ref = ref[(t[ref] >= lo) & (t[ref] < hi - 1.)]
T = np.median(np.diff(t[ref]))
print(f"cycle {T:.3f} s from {len(ref)} right extensor onsets; {len(cells)} cells recorded")
rows = []
for k, name in enumerate(cells):
    v = V[:, k]
    if v.max() - v.min() < .3:
        continue
    thr = .5 * (v.max() + v.min())
    ons, pk = [], []
    for a in ref:
        b = t[a] + T
        seg = (t >= t[a]) & (t < b)
        tt, vv = t[seg], v[seg]
        if len(tt) == 0:
            continue
        c = np.flatnonzero((vv[:-1] <= thr) & (vv[1:] > thr))
        ons.append(100. * (tt[c[0] + 1] - t[a]) / T if len(c) else np.nan)
        pk.append(100. * (tt[np.argmax(vv)] - t[a]) / T)
    rows.append((np.nanmean(pk), np.nanstd(pk), np.nanmean(ons), name, v.min(), v.max()))
for side, col in (("r", "right_vertical_GRF_N"), ("l", "left_vertical_GRF_N")):
    fz = S[:, cols.index(col)]
    on = up(fz, 37.); off = down(fz, 37.)
    on = np.array([x for x in on if not fz[max(0, x - 60):x].any()], int)  # a landing follows at least 0.12 s unloaded
    off = np.array([x for x in off if fz[max(0, x - 120):x].mean() > .9], int)  # a lift-off follows a held contact
    if side == "l":
        j = cells.index("RG_E_l"); rl = V[:, j]
        ref = up(rl, .5 * (rl.max() + rl.min())); ref = ref[(t[ref] >= lo) & (t[ref] < hi - 1.)]
    def ph(ix):
        out = []
        for x in ix:
            before = ref[t[ref] <= ta[x]]
            if (lo <= ta[x] < hi) and len(before):
                out.append(100. * (ta[x] - t[before[-1]]) / T)
        return out

    print(f"foot {side}: landings {len(on[(ta[on] >= lo) & (ta[on] < hi)])}, mean landing phase {np.mean(ph(on)) if len(on) else float('nan'):.0f} %, lift-off phase {np.mean(ph(off)) if len(off) else float('nan'):.0f} %")
print(f"{'peak %':>7s} {'spread':>6s} {'onset %':>7s}  cell                       min    max mV")
for pk, sd, on, name, vmin, vmax in sorted(rows, key=lambda r: (np.nan_to_num(r[0], nan=999), r[3])):
    if flt and not any(f in name for f in flt.split(",")):
        continue
    print(f"{pk:7.1f} {sd:6.1f} {on:7.1f}  {name:26s} {vmin:5.2f} {vmax:5.2f}")
tm, C = al["t"].astype(float), al["ctrl"].astype(float)
if C.shape[1] == len(act_names):
    acts = act_names
    for mus in ("vas_int_r", "vas_lat_r", "rect_fem_r", "iliacus_r", "psoas_r", "bifemsh_r", "semimem_r", "glut_max1_r"):
        if mus not in acts:
            continue
        v = C[:, acts.index(mus)]
        fz = S[:, cols.index("right_vertical_GRF_N")]
        land = up(fz, 37.); land = np.array([x for x in land if (lo <= ta[x] < hi) and not fz[max(0, x - 60):x].any()], int)
        pre = [v[np.argmin(abs(tm - (ta[x] - d)))] for d in (.24, .12, .06, 0.) for x in land]
        print(f"activation {mus:12s} at 0.24 s, 0.12 s, 0.06 s before landing and at landing: " + " ".join(f"{np.mean(pre[k::4]):.3f}" for k in range(4)))
