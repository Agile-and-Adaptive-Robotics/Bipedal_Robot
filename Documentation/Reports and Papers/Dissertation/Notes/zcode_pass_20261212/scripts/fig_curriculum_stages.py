"""Curriculum stages of the BiW2Lvar+ controller on the human model: rhythm, pattern, and motor activity with joints.

Plots the four saved stage trials only; no simulation. Needs the myo interpreter (mujoco for the joint addresses).

    D:\\Anaconda\\envs\\myo\\python.exe -W ignore fig_curriculum_stages.py <out folder>
"""
import hashlib
import json
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figstyle as fs
import matplotlib.pyplot as plt

C = Path(r"D:\temp\biw2l_lumbar_campaign_dec10\coupled\runs")
out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
CASES = [  # title, run folder, time window (s)
    ("Stage 1\nAir, no sensory\ninput", "air1_cmdC", (7.0, 11.0)),
    ("Stage 2\nAir, sensory\ninput on", "air2_matchB", (7.0, 11.0)),
    ("Stage 3\nStanding", "paired_s3", (4.0, 7.998)),
    ("Stage 4\nSupport at\nthe pelvis", "ground_q05_on", (7.0, 11.0)),
]
runs, record = [], []
for title, run, win in CASES:
    d = C / run
    mj = mujoco.MjModel.from_binary_path(str(d / "model.mjb"))
    adr = {j: int(mj.joint(n).qposadr[0]) for j, n in (("hip_r", "hip_flexion_r"), ("knee_r", "knee_angle_r"), ("hip_l", "hip_flexion_l"), ("knee_l", "knee_angle_l"))}
    a = np.load(d / "config.aligned.npz")
    n = np.load(d / "config.npz")
    s = np.load(d / "config.assistance.npz")
    cells = [str(x) for x in a["cells"]]
    neuro = [str(x) for x in n["neuro_names"]]
    acts = [str(x) for x in n["key_acts"]]
    cols = [str(x) for x in s["columns"]]
    ta, tn, ts = a["t"].astype(float), n["t"].astype(float), s["samples"][:, cols.index("t")].astype(float)
    w = (ta >= win[0]) & (ta <= win[1])
    V = a["V"].astype(float)
    rg = V[:, cells.index("RG_E_r")]
    on = np.flatnonzero((rg[1:] > 0.0) & (rg[:-1] <= 0.0)) + 1
    t5 = (ta >= 5) & (ta <= 13)
    ons = ta[on[(ta[on] >= 5) & (ta[on] <= 13)]]
    per = np.diff(ons)
    per = per[per > 1.0]
    summ = json.loads((d / "summary.json").read_text(encoding="utf-8"))
    print("%-8s RG_E_r burst period over 5-13 s: mean %.4f s (%d intervals); summary knee_cycles %s, step_contact_cycles %s" % (
        run, per.mean() if len(per) else float("nan"), len(per), summ.get("knee_cycles"), summ.get("step_contact_cycles")))
    runs.append(dict(title=title, win=win, ta=ta[w], tn=tn[(tn >= win[0]) & (tn <= win[1])], ts=ts[(ts >= win[0]) & (ts <= win[1])],
                     V={c: V[w, i] for i, c in enumerate(cells)}, neuro=neuro, N=n["neuro"][((tn >= win[0]) & (tn <= win[1]))].astype(float),
                     act=acts, A=n["act"][(tn >= win[0]) & (tn <= win[1])].astype(float),
                     q=n["qfull"][(tn >= win[0]) & (tn <= win[1])].astype(float), adr=adr,
                     load=s["samples"][(ts >= win[0]) & (ts <= win[1])][:, [cols.index("right_vertical_GRF_N"), cols.index("left_vertical_GRF_N")]].astype(float)))
    record.append(dict(panel=title.replace("\n", " "), folder=str(d), window_s=list(win),
                       aligned_sha256=hashlib.sha256((d / "config.aligned.npz").read_bytes()).hexdigest()[:16],
                       rg_burst_period_s=float(per.mean()) if len(per) else None, rg_bursts_in_window=int(len(ons))))

ROWS = [  # label, kind, keys, (color, style, color, style), limits (None = shared auto), ticks
    ("Leg RG\n(mV)", "V", ("RG_E_r", "RG_F_r"), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (-5.0, 8.0), [0, 5]),
    ("Leg PF\n(mV)", "N", ("PF_KNEE-E_r", "PF_KNEE-F_r"), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), None, [-1.5, 0, 1.5]),
    ("Bending\nPF (mV)", "V", ("PF_FUNC_LUM_X_P_mid", "PF_FUNC_LUM_X_N_mid"), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (-4.2, 3.6), [-2.5, 0, 2.5]),
    ("Rotation\nPF (mV)", "V", ("PF_FUNC_LUM_Y_N_mid", "PF_FUNC_LUM_Y_P_mid"), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (-4.2, 3.6), [-2.5, 0, 2.5]),
    ("Erector\nMN (mV)", "V", ("MN_ercspn_r", "MN_ercspn_l"), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (1.0, 2.7), [1.5, 2.0, 2.5]),
    ("Oblique\nMN (mV)", "V", ("MN_intobl_r", "MN_intobl_l"), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (0.4, 2.1), [1.0, 1.5, 2.0]),
    ("Knee\nmuscles", "A", ("vas_lat_r", "semimem_r"), (fs.GREEN, fs.SOLID, fs.GREEN, fs.DASHED), (0, 0.5), [0, 0.25, 0.5]),
    ("Knee\n(deg)", "q", ("knee_r", "knee_l"), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (-8, 96), [0, 50]),
    ("Load\n(N)", "load", (0, 1), (fs.BLUE, fs.SOLID, fs.RED, fs.DASHED), (-60, 1300), [0, 600, 1200]),
]
fs.setup()
NR, NC = len(ROWS), len(runs)
fig, axes = plt.subplots(NR, NC, figsize=(fs.WIDE, 6.60), sharey="row")
fig.subplots_adjust(left=0.135, right=0.995, bottom=0.075, top=0.872, wspace=0.10, hspace=0.17)
limits = {}
for i, (ylab, kind, keys, style, lim, ticks) in enumerate(ROWS):
    vals = []
    for j, r in enumerate(runs):
        if kind == "V":
            y = np.stack([r["V"][k] for k in keys], axis=1)
            t = r["ta"]
        elif kind == "N":
            y = np.stack([r["N"][:, r["neuro"].index(k)] for k in keys], axis=1)
            t = r["tn"]
        elif kind == "A":
            y = np.stack([r["A"][:, r["act"].index(k)] for k in keys], axis=1)
            t = r["tn"]
        elif kind == "q":
            y = np.stack([np.degrees(r["q"][:, r["adr"][k]]) * (-1 if k.startswith("knee") else 1) for k in keys], axis=1)
            t = r["tn"]
        else:
            y, t = r["load"], r["ts"]
        vals.append(y)
        ax = axes[i, j]
        for c in range(2):
            ax.plot(t, y[:, c], color=style[2 * c], lw=1.0, ls=style[2 * c + 1])
        ax.set_xlim(r["win"])
        if j == 0:
            ax.set_ylabel(ylab)
        if i == NR - 1:
            ax.set_xlabel("Time (s)", labelpad=2)
        ax.set_xticks([int(r["win"][0]) + k for k in (1, 3) if int(r["win"][0]) + k <= r["win"][1]])
    allv = np.concatenate([v.ravel() for v in vals[1:]])   # Stage 3 ramps from rest and is left out of the shared scale
    if lim == "auto":
        lo, hi = float(allv.min()), float(allv.max())
        pad = 0.08 * (hi - lo) if hi > lo else 1.0
        limits[i] = (lo - pad, hi + pad)
    elif lim is None:
        limits[i] = None
    else:
        limits[i] = lim
    if limits[i] is not None:
        for j in range(NC):
            axes[i, j].set_ylim(limits[i])
    if ROWS[i][5]:
        axes[i, 0].set_yticks(ROWS[i][5])
for j, r in enumerate(runs):
    axes[0, j].set_title(r["title"], fontsize=10, pad=4, linespacing=1.05)
fig.text(0.012, 0.982, "Blue: right side or extensor cell. Red: left side or flexor cell. Solid and dashed lines alternate.", fontsize=10, va="center")
fig.text(0.012, 0.952, "Green: knee muscles. Time 7 to 11 s in Stages 1, 2, and 4; 4 to 8 s in Stage 3.", fontsize=10, va="center")
fs.letters(fig, axes[:, 0])
fs.save(fig, "app_curriculum_traces", out)
(out / "app_curriculum_traces_sources.json").write_text(json.dumps(record, indent=1), encoding="utf-8")
for i, (ylab, kind, keys, style, lim, ticks) in enumerate(ROWS):
    print("%-20s shared limits %s" % (ylab.replace("\n", " "), limits[i]))
print("saved to", out)
