"""Layer-specific deletions in the reduced Deng circuit: cell voltages and joint angles of the four controls of Table F1.

Plots saved recordings only; no simulation.

    D:\\Anaconda\\python.exe -W ignore fig_layer_deletions.py <out folder>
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

S = Path(r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\reports_20261028_publication_flow")
out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
NAMES = ["RG_HC_ext", "RG_HC_flx", "RG_IN_ext", "RG_IN_flx", "PF_hip_HC_ext", "PF_hip_HC_flx", "PF_ka_HC_ext",
         "PF_ka_HC_flx", "PF_hip_IN_ext", "PF_hip_IN_flx", "PF_ka_IN_ext", "PF_ka_IN_flx", "MN_hip_ext", "MN_hip_flx"]
COL = {n: i for i, n in enumerate(NAMES)}
AVG_S = 0.1     # moving average applied to joint angles for display


def results(folder):
    return {r["condition"]: r for r in json.loads((S / folder / "stimulus_results.json").read_text(encoding="utf-8"))}


def movavg(x, seconds, dt=0.002):
    n = int(round(seconds / dt))
    return np.convolve(x, np.ones(n) / n, mode="same")


rc, rl = results("stimulus_controls"), results("stimulus_long_controls")
CASES = [  # title, folder, file, condition, color
    ("PF, +50 nA\n1.0 s", "stimulus_controls", "PF_plus50_1", "PF_plus50_1", fs.BLUE),
    ("RG, +50 nA\n3.876 s", "stimulus_long_controls", "RG_plus50_2cycles", "RG_plus50_2cycles", fs.BLUE),
    ("PF, +50 nA\n3.876 s", "stimulus_long_controls", "PF_plus50_2cycles", "PF_plus50_2cycles", fs.BLUE),
    ("MN, -500 nA\n3.876 s", "stimulus_long_controls", "MNflex_minus500_2cycles", "MNflex_minus500_2cycles", fs.BLUE),
]
record = []
runs = []
base_c = np.load(S / "stimulus_controls" / "baseline.npz")
base_l = np.load(S / "stimulus_long_controls" / "baseline.npz")
same = max(float(np.abs(base_c[k] - base_l[k]).max()) for k in ("t", "V", "motor", "q"))
print("two saved baselines: largest difference", same)
base = base_l
t = base["t"]
for title, folder, stem, cond, color in CASES:
    p = S / folder / (stem + ".npz")
    z = np.load(p)
    r = (rc if folder == "stimulus_controls" else rl)[cond]
    i0 = int(np.argmin(np.abs(t - r["start_s"])))
    i1 = int(np.argmin(np.abs(t - (r["start_s"] + r["duration_s"]))))
    pre = float(np.abs(z["V"][:i0] - base["V"][:i0]).max())
    first = int(np.argmax((np.abs(z["V"] - base["V"]) > 1e-9).any(axis=1)))
    print("%-22s onset %.4f s (first differing sample %.3f s), offset %.4f s, max difference before onset %.3g mV" % (
        title.replace("\n", " "), r["start_s"], t[first], t[i1], pre))
    record.append(dict(panel=title.replace("\n", " "), file=str(p), sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                       start_s=r["start_s"], duration_s=r["duration_s"], current_nA=r["current_nA"], target=r["target"],
                       RG_phase_residual_cycles=r["RG_phase_residual_cycles"],
                       motor_phase_residual_cycles=r["motor_phase_residual_cycles"], classification=r["classification"],
                       first_differing_sample_s=float(t[first]), max_difference_before_onset_mV=pre))
    runs.append((title, z, t[i0], t[i1], color))

T0, T1 = 8.0, 17.0
w = (t >= T0) & (t <= T1)
fs.setup()
ROWS = [
    ("RG\n(mV)", ["RG_HC_ext", "RG_HC_flx"]),
    ("Hip PF\n(mV)", ["PF_hip_HC_ext", "PF_hip_HC_flx"]),
    ("Knee-ankle\nPF (mV)", ["PF_ka_HC_ext", "PF_ka_HC_flx"]),
    ("Hip MN\n(mV)", ["MN_hip_ext", "MN_hip_flx"]),
    ("Hip\n(deg)", None),
    ("Knee\n(deg)", None),
    ("Ankle\n(deg)", None),
]
NR = len(ROWS)
fig, axes = plt.subplots(NR, 4, figsize=(fs.WIDE, 6.60), sharex=True, sharey="row")
fig.subplots_adjust(left=0.145, right=0.995, bottom=0.10, top=0.878, wspace=0.10, hspace=0.10)
for j, (title, z, s0, s1, color) in enumerate(runs):
    for i, (ylab, cells) in enumerate(ROWS):
        ax = axes[i, j]
        ax.axvspan(s0, s1, color="#DDCC77", alpha=0.3, lw=0)
        if cells:
            for name, style in zip(cells, (fs.SOLID, fs.DASHED)):
                ax.plot(t[w], base["V"][w, COL[name]], color=fs.GRAY, lw=0.7, ls=style, zorder=2)
                ax.plot(t[w], z["V"][w, COL[name]], color=color, lw=1.0, ls=style, zorder=3)
            ax.set_ylim(-106 if i == 3 else -71, -22 if i == 3 else 18)
            ax.set_yticks([-100, -50] if i == 3 else [-60, -30, 0])
        else:
            k = i - 4
            qb, qz = np.degrees(base["q"][w, k]), np.degrees(z["q"][w, k])
            ab, az = movavg(np.degrees(base["q"][:, k]), AVG_S)[w], movavg(np.degrees(z["q"][:, k]), AVG_S)[w]
            ax.plot(t[w], qb, color=fs.GRAY, lw=0.4, alpha=0.45, zorder=2)
            ax.plot(t[w], qz, color=color, lw=0.4, alpha=0.35, zorder=2)
            ax.plot(t[w], ab, color=fs.GRAY, lw=1.6, zorder=3)
            ax.plot(t[w], az, color=color, lw=1.6, zorder=4)
            lo, hi = min(qb.min(), qz.min()), max(qb.max(), qz.max())
            pad = 0.08 * (hi - lo)
            ax.set_ylim(lo - pad, hi + pad)
            ax.set_yticks([-100, 0, 100] if k == 2 else ([-50, 0, 50] if k == 1 else [-25, 0, 25]))
        if i == 0:
            ax.set_title(title, fontsize=10, pad=4, linespacing=1.05)
        if j == 0:
            ax.set_ylabel(ylab)
        if i == NR - 1:
            ax.set_xlabel("Time (s)", labelpad=2)
            ax.set_xticks([8, 10, 12, 14, 16])
        ax.set_xlim(T0, T1)
fig.text(0.012, 0.982, "Neural rows: membrane voltage; solid = extensor cell, dashed = flexor cell, gray = baseline.",
         fontsize=10, va="center")
fig.text(0.012, 0.952, "Shaded band: current applied. Joint rows: angle in degrees; thin = recorded, heavy = 0.1 s average.",
         fontsize=10, va="center")
fs.letters(fig, axes[:, 0])
fs.save(fig, "app_layer_deletion_traces", out)
(out / "app_layer_deletion_traces_sources.json").write_text(json.dumps(record, indent=1), encoding="utf-8")
for i, (ylab, cells) in enumerate(ROWS[4:], start=4):
    print(ylab.replace("\n", " "), "baseline range in window (deg): %.1f to %.1f" % (
        np.degrees(base["q"][w, i - 4]).min(), np.degrees(base["q"][w, i - 4]).max()))
print("saved to", out)
