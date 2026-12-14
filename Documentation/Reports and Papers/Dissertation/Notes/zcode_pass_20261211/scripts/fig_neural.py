"""Nerve signals from the rhythm cells through the pattern cells to the motor layers, without and with afferent feedback.

    D:\\Anaconda\\envs\\myo\\python.exe fig_neural.py <output png> <label without> <trial without> <label with> <trial with> [first s] [last s]

Left column: every sensory synapse cut. Right column: sensory synapses at the gains found in air. Rows: right rhythm
cells, right hip pattern cells, right knee pattern cells, then the mean command to six motor layers of the right leg.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import mujoco  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
out = sys.argv[1]
cols = [(sys.argv[2], sys.argv[3]), (sys.argv[4], sys.argv[5])]
t0 = float(sys.argv[6]) if len(sys.argv) > 6 else 4.5
t1 = float(sys.argv[7]) if len(sys.argv) > 7 else 8.5
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
BLUE, RED, GREEN = "#4477AA", "#EE6677", "#228833"
GROUPS = [("Hip flexor motor neurons", ("iliacus", "psoas", "sar", "tfl", "grac")),
          ("Hip extensor motor neurons", ("glut_max1", "glut_max2", "glut_max3", "semimem", "semiten", "bifemlh")),
          ("Knee extensor motor neurons", ("vas_med", "vas_int", "vas_lat", "rect_fem")),
          ("Knee flexor motor neurons", ("bifemsh",)),
          ("Ankle plantarflexor motor neurons", ("soleus", "med_gas", "lat_gas")),
          ("Ankle dorsiflexor motor neurons", ("tib_ant",))]
ROWS = [("RG_E_r", "RG_F_r", "Rhythm cells"), ("PF_HIP-E_r", "PF_HIP-F_r", "Hip pattern cells"), ("PF_KNEE-E_r", "PF_KNEE-F_r", "Knee pattern cells")]
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
fig, axes = plt.subplots(9, 2, figsize=(6.6, 9.6), sharex=True, sharey="row")
peaks = {}
for j, (label, name) in enumerate(cols):
    n = np.load(str(HERE / name / "config.neurons.npz"), allow_pickle=False)
    cells = [str(x) for x in n["cells"]]
    v = n["voltage"]
    tn = np.arange(len(v)) * .002 + .002
    a = np.load(str(HERE / name / "config.aligned.npz"), allow_pickle=False)
    m = mujoco.MjModel.from_binary_path(str(HERE / name / "model.mjb"))
    acts = [mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_ACTUATOR, i) for i in range(m.nu)]
    ta, ctrl = a["t"], a["ctrl"]
    for i, (e_cell, f_cell, rname) in enumerate(ROWS):
        k = (tn >= t0) & (tn <= t1)
        axes[i, j].plot(tn[k] - t0, v[k, cells.index(e_cell)], "-", color=BLUE, lw=1.0)
        axes[i, j].plot(tn[k] - t0, v[k, cells.index(f_cell)], "--", color=RED, lw=1.0)
        if j == 0:
            axes[i, j].set_ylabel(rname + "\n(mV)", fontsize=8)
    for g, (gname, members) in enumerate(GROUPS):
        idx = [acts.index(x + "_r") for x in members if x + "_r" in acts]
        k = (ta >= t0) & (ta <= t1)
        y = ctrl[k][:, idx].mean(axis=1)
        axes[3 + g, j].plot(ta[k] - t0, y, color=GREEN, lw=1.0)
        peaks[g] = max(peaks.get(g, 0.), float(y.max()))
        if j == 0:
            axes[3 + g, j].set_ylabel(gname.replace(" motor neurons", " MNs") + "\ncommand", fontsize=7)
for g in range(len(GROUPS)):
    axes[3 + g, 0].set_ylim(-0.03, 1.2 * max(0.2, peaks[g]))
for i in range(9):
    axes[i, 0].text(-0.3, 1.0, "(" + "ABCDEFGHI"[i] + ")", transform=axes[i, 0].transAxes, fontsize=9, fontweight="bold", ha="right", va="top")
for ax in axes[-1, :]:
    ax.set_xlabel("Time (s)")
axes[0, 0].set_title(cols[0][0], fontsize=8, loc="left")
axes[0, 1].set_title(cols[1][0], fontsize=8, loc="left")
handles = [Line2D([0], [0], color=BLUE, lw=1.2, label="Extensor cell of the pair"),
           Line2D([0], [0], color=RED, lw=1.2, ls="--", label="Flexor cell of the pair"),
           Line2D([0], [0], color=GREEN, lw=1.2, label="Mean command to a motor layer")]
fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=7, bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(h_pad=0.7, rect=(0, 0.028, 1, 1))
fig.savefig(out, dpi=200)
fig.savefig(str(out).rsplit(".", 1)[0] + ".pdf")
print(out)
