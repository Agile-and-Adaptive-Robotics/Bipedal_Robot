"""W2L pathway interventions with the pelvic harness: rhythm-generator voltage, joint angles, heel force, and travel.

Plots saved 30 s replay recordings only; no simulation. Those recordings hold the rhythm-generator extensor
voltages, joint angles, contact forces and body position. They do not hold pattern-formation or motor-neuron
voltages, so no such rows are drawn.

    D:\\Anaconda\\python.exe -W ignore fig_w2l_interventions.py <out folder>
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figstyle as fs
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

R = Path(r"D:\temp\zcode_dissertation_review\session_20261122\replay9_w2l")
out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
CASES = [  # title, file stem, table row label
    ("Intact", "panel_control", "None, lift 25 %"),
    ("Ib inputs\nremoved", "panel_del_Ib", "Group Ib inputs removed"),
    ("All tested\nsensory inputs\nremoved", "panel_del_all_feedback", "Contact feedback and the other tested sensory projections removed together"),
    ("Renshaw\npathway\nremoved", "panel_del_Renshaw", "Removal of the Renshaw pathway"),
    ("Commissural\npathway\nremoved", "panel_del_commissural", "Removal of the commissural pathway"),
]
TABLE = {  # Table F21: left, right, median phase, displacement (m)
    "panel_control": (34, 22, 0.498, 2.239), "panel_del_Ib": (19, 20, 0.494, 2.302),
    "panel_del_all_feedback": (20, 31, 0.223, 1.996), "panel_del_Renshaw": (17, 15, 0.497, 0.081),
    "panel_del_commissural": (25, 2, None, None),
}
LEFT, RIGHT = fs.BLUE, "#D55E00"
Z0, Z1 = 12.0, 18.0        # zoom window (s)
F0, F1 = 4.0, 30.0         # full window (s)


def primary(f, t, thr=20.0, merge_s=0.45):
    """Rising edges above thr, merged when closer than merge_s (the evaluator's rule)."""
    on = f > thr
    st = np.flatnonzero(on[1:] & ~on[:-1]) + 1
    prim = []
    for x in st:
        if not prim or (t[x] - t[prim[-1]]) > merge_s:
            prim.append(int(x))
    return prim


record, runs = [], []
for title, stem, row in CASES:
    p = R / (stem + ".npz")
    z = np.load(p)
    t = z["t"]
    w = (t >= 4.5) & (t < 30.0)
    pL, pR = primary(z["heelF"][w, 0], t[w]), primary(z["heelF"][w, 1], t[w])
    fwd = float(z["com"][w][-1, 0] - z["com"][w][0, 0])
    exp = TABLE[stem]
    ok = (len(pL), len(pR)) == exp[:2] and (exp[3] is None or abs(fwd - exp[3]) < 0.0005)
    print("%-34s strikes %d/%d (table %d/%d), forward %.4f m (table %s) -> %s" % (
        title.replace("\n", " "), len(pL), len(pR), exp[0], exp[1], fwd, exp[3], "matches" if ok else "MISMATCH"))
    record.append(dict(panel=title.replace("\n", " "), table_row=row, file=str(p), sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                       left_strikes=len(pL), right_strikes=len(pR), forward_displacement_m=fwd, zoom_window_s=[Z0, Z1]))
    runs.append((title, z, t[w][pL], t[w][pR]))

fs.setup()
fig, axes = plt.subplots(6, len(CASES), figsize=(fs.WIDE, 6.60), sharey="row")
fig.subplots_adjust(left=0.135, right=0.995, bottom=0.115, top=0.855, wspace=0.10, hspace=0.44)
NR = 6
for j, (title, z, sL, sR) in enumerate(runs):
    t = z["t"]
    zx, fx = (t >= Z0) & (t <= Z1), (t >= F0) & (t <= F1)
    q = -z["q"]      # flexion positive
    series = [
        (zx, z["rgE"], "RG-E\n(mV)"),
        (zx, q[:, [0, 3]], "Hip flexion\n(deg)"),
        (zx, q[:, [1, 4]], "Knee flexion\n(deg)"),
        (zx, z["heelF"], "Heel force\n(N)"),
        (fx, z["heelF"], "Heel force\n(N)"),
    ]
    for i, (m, y, ylab) in enumerate(series):
        ax = axes[i, j]
        for c, (col, ls) in enumerate(zip((LEFT, RIGHT), (fs.SOLID, fs.DASHED))):
            ax.plot(t[m], y[m, c], color=col, lw=1.0 if i < 4 else 0.6, ls=ls)
        if i in (3, 4):
            ylim = ax.get_ylim()
            for s, col in ((sL, LEFT), (sR, RIGHT)):
                ss = s[(s >= (Z0 if i == 3 else F0)) & (s <= (Z1 if i == 3 else F1))]
                ax.plot(ss, np.full(len(ss), ylim[0] + 0.04 * (ylim[1] - ylim[0])), "|", color=col, ms=7, mew=1.2)
        if j == 0:
            ax.set_ylabel(ylab)
        if i == 0:
            ax.set_title(title, fontsize=10, pad=4, linespacing=1.05)
    ax = axes[5, j]
    x0 = float(np.interp(4.5, t, z["com"][:, 0]))
    ax.plot(t[fx], z["com"][fx, 0] - x0, color=fs.BLACK, lw=1.2)
    ax.set_yticks([0, 1, 2])
    ax.set_ylim(-0.45, 2.75)
    ax.set_xticks([4, 12, 20, 28])
    ax.set_xlim(F0, F1)
    if j == 0:
        ax.set_ylabel("Forward travel\nof the body (m)")
    if j == 0:
        pass
    for i in range(5):
        ax = axes[i, j]
        ax.set_xlim(*( (Z0, Z1) if i < 4 else (F0, F1) ))
        if i < 4:
            ax.set_xticks([13, 16])
        else:
            ax.set_xticks([4, 12, 20, 28])
        if i in (4, 5):
            ax.set_xlabel("Time (s)", labelpad=2)
    axes[5, j].set_xlabel("Time (s)", labelpad=2)
lo = min(ax.get_ylim()[0] for ax in axes[4])
hi = max(ax.get_ylim()[1] for ax in axes[4])
for ax in axes[4]:
    ax.set_ylim(lo, hi)
fig.text(0.012, 0.985, "Blue solid = left; orange dashed = right.", fontsize=10, va="center")
fig.text(0.012, 0.958, "Rows (A) to (D): 12 to 18 s. Rows (E) and (F): 4 to 30 s.", fontsize=10, va="center")
fig.text(0.012, 0.931, "Ticks: counted heel strikes. Travel: forward position from its value at 4.5 s.", fontsize=10, va="center")
fs.letters(fig, [axes[0, 0], axes[1, 0], axes[2, 0], axes[3, 0], axes[4, 0], axes[5, 0]])
fs.save(fig, "app_w2l_intervention_traces", out)
(out / "app_w2l_intervention_traces_sources.json").write_text(json.dumps(record, indent=1), encoding="utf-8")
print("saved to", out)
