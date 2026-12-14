"""Kinematic overlays: right hip and right knee of the model over one cycle, against a human walking reference.

    D:\\Anaconda\\envs\\myo\\python.exe fig_overlay.py <output png> <label>=<trial> [<label>=<trial> ...]

Each column is one trial. Phase zero is the onset of the right extensor rhythm cell; every complete right cycle
between 4 s and 14 s is resampled to 100 bins and averaged (the band is the range over those cycles). The human curve
is the predictive walking record at 0.75 m per s from the gait reference library.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import mujoco  # noqa: E402
import numpy as np  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
out = sys.argv[1]
trials = [x.split("=", 1) for x in sys.argv[2:]]
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
REF = np.load(r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\gait_refs\ong_speed_075.npz", allow_pickle=False)
mj = mujoco.MjModel.from_xml_path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml")
Q = dict(hip=int(mj.joint("hip_flexion_r").qposadr[0]), knee=int(mj.joint("knee_angle_r").qposadr[0]))
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
fig, axes = plt.subplots(2, len(trials), figsize=(1.32 * len(trials), 3.5), sharex=True, sharey="row", squeeze=False)
ph = np.linspace(0, 100, 101)
for j, (label, name) in enumerate(trials):
    n = np.load(str(HERE / name / "config.neurons.npz"), allow_pickle=False)
    cells = [str(x) for x in n["cells"]]
    v = n["voltage"][:, cells.index("RG_E_r")]
    tn = np.arange(len(v)) * .002 + .002
    on = np.flatnonzero((v[:-1] <= 0.) & (v[1:] > 0.)) + 1
    on = tn[on]
    a = np.load(str(HERE / name / "config.aligned.npz"), allow_pickle=False)
    t, q = a["t"], a["qpos"]
    for r, (key, sign) in enumerate((("hip", 1.), ("knee", -1.))):
        cycles = []
        for s, e in zip(on[:-1], on[1:]):
            if s < 4. or e > 14.:
                continue
            cycles.append(np.interp(s + ph / 100. * (e - s), t, sign * np.degrees(q[:, Q[key]])))
        cycles = np.array(cycles)
        color = "#EE6677" if j % 2 else "#4477AA"
        axes[r, j].plot(np.linspace(0, 100, len(REF["r_" + key])), REF["r_" + key], color="black", lw=1.4, label="Human reference" if j == 0 else None)
        if len(cycles):
            axes[r, j].plot(ph, cycles.mean(axis=0), color=color, lw=1.2, label=label if r == 0 else None)
            axes[r, j].fill_between(ph, cycles.min(axis=0), cycles.max(axis=0), color=color, alpha=.15, lw=0)
        axes[r, j].axhline(0, color="gray", lw=.5)
        axes[r, j].set_xlim(0, 100)
        if r == 0:
            axes[r, j].set_title(f"{label} ({len(cycles)} cycles)", fontsize=9)
        if j == 0:
            axes[r, j].set_ylabel(("Hip angle (deg)" if r == 0 else "Knee bend (deg)"), fontsize=9)
            axes[r, j].text(-0.3, 1.0, "(" + "AB"[r] + ")", transform=axes[r, j].transAxes, fontsize=10, fontweight="bold", ha="right", va="top")
        axes[r, j].set_xlabel("Cycle (percent)")
axes[0, 0].legend(loc="upper left", fontsize=7)
fig.tight_layout()
fig.savefig(out, dpi=200)
fig.savefig(str(out).rsplit(".",1)[0]+".pdf")
print(out)
