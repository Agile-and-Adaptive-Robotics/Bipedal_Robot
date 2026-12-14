"""AARL biped with the virtual pelvic harness: rhythm, pattern, and motor-neuron voltages with knee and foot load.

Plots the saved trial of record only; no simulation.

    D:\\Anaconda\\python.exe -W ignore fig_cad_traces.py <out folder>
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figstyle as fs
import matplotlib.pyplot as plt

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
CAD = Path(r"D:\Users\Ben Bolen\CAD3DOF_20261102\contact_handover_20261103\runs\clearance77p5_damped.npz")
T0, T1 = 22.0, 26.0
meta = json.loads(CAD.with_suffix(".json").read_text(encoding="utf-8"))
z = np.load(CAD)
t = z["time"].astype(float)
pf_names = meta["pf_names"]
act = meta["actuator_names"]
rg, pf, mn = z["rg"].astype(float), z["pf_voltage"].astype(float), z["mn_voltage"].astype(float)


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


print("pf voltage columns:", pf_names)
print("correlation of each rg column with PF_E1_r, PF_F1_r, PF_E1_l, PF_F1_l:")
for k in range(rg.shape[1]):
    print("   rg[:, %d]" % k, ["%+.2f" % corr(rg[:, k], pf[:, pf_names.index(n)]) for n in ("PF_E1_r", "PF_F1_r", "PF_E1_l", "PF_F1_l")])
print("mn columns sample:", act[:8], "... has iliacus_r:", "iliacus_r" in act, "glut_max3_r:", "glut_max3_r" in act, "vas_med_r:", "vas_med_r" in act, "bifemsh_r:", "bifemsh_r" in act)
# assign the rg columns from the correlation: the column most positively correlated with the right extensor PF is RG_E_r
E1r, F1r, E1l, F1l = (pf[:, pf_names.index(n)] for n in ("PF_E1_r", "PF_F1_r", "PF_E1_l", "PF_F1_l"))
rgE_r = int(np.argmax([corr(rg[:, k], E1r) for k in range(rg.shape[1])]))
rgF_r = int(np.argmax([corr(rg[:, k], F1r) for k in range(rg.shape[1])]))
assert rgE_r != rgF_r
print("assigned RG_E_r = rg[:, %d], RG_F_r = rg[:, %d]" % (rgE_r, rgF_r))
w = (t >= T0) & (t <= T1)
load = z["contact_loads"].astype(float).sum(axis=2)
knee = -np.degrees(z["knee_coordinate"].astype(float))      # flexion positive
fs.setup()
ROWS = [
    ("RG\n(mV)", np.stack([rg[:, rgE_r], rg[:, rgF_r]], axis=1), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (-4.5, 8.0), [0, 5]),
    ("PF\n(mV)", np.stack([pf[:, pf_names.index("PF_E1_r")], pf[:, pf_names.index("PF_F1_r")]], axis=1), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (-4.5, 8.0), [0, 5]),
    ("Hip MNs\n(mV)", np.stack([mn[:, act.index("glut_max3_r")], mn[:, act.index("iliacus_r")]], axis=1), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (-0.3, 5.3), [0, 2.5, 5]),
    ("Knee MNs\n(mV)", np.stack([mn[:, act.index("vas_med_r")], mn[:, act.index("bifemsh_r")]], axis=1), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (-0.3, 5.3), [0, 2.5, 5]),
    ("Knee flexion\n(deg)", knee, (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), None, [20, 40, 60]),
    ("Foot load\n(N)", load, (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), None, None),
]
fig, axes = plt.subplots(len(ROWS), 1, figsize=(4.5, 6.0), sharex=True)
fig.subplots_adjust(left=0.215, right=0.97, bottom=0.08, top=0.925, hspace=0.22)
for i, (ylab, y, style, lim, ticks) in enumerate(ROWS):
    ax = axes[i]
    for c in range(2):
        ax.plot(t[w], y[w, c], color=style[2 * c], lw=1.0, ls=style[2 * c + 1])
    ax.set_xlim(T0, T1); ax.set_xticks([22, 23, 24, 25, 26])
    ax.tick_params(labelbottom=(i == len(ROWS) - 1))
    ax.set_ylabel(ylab)
    if lim is None:
        lo, hi = float(y[w].min()), float(y[w].max())
        pad = 0.08 * (hi - lo) if hi > lo else 1.0
        lim = (lo - pad, hi + pad)
    ax.set_ylim(lim)
    if ticks:
        ax.set_yticks([k for k in ticks if lim[0] <= k <= lim[1]])
    if i == len(ROWS) - 1:
        ax.set_xlabel("Time (s)", labelpad=2)
fig.text(0.02, 0.978, "AARL biped. Neural rows: solid = extensor, dashed = flexor.", fontsize=10, va="center")
fig.text(0.02, 0.948, "Last two rows: solid = right leg, dashed = left leg.", fontsize=10, va="center")
fs.letters(fig, list(axes))
fs.save(fig, "app_cad_traces", out)
(out / "app_cad_traces_sources.json").write_text(json.dumps(dict(file=str(CAD), sha256=hashlib.sha256(CAD.read_bytes()).hexdigest()[:16], window_s=[T0, T1],
                                                                 rg_columns=dict(RG_E_r=rgE_r, RG_F_r=rgF_r),
                                                                 mn_columns=dict(iliacus_r=act.index("iliacus_r"), glut_max3_r=act.index("glut_max3_r"), vas_med_r=act.index("vas_med_r"), bifemsh_r=act.index("bifemsh_r"))), indent=1), encoding="utf-8")
print("saved to", out)
