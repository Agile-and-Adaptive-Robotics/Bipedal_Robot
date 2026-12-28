#!/usr/bin/env python
"""Signed human-vs-robot torque curves, journal figure standard.

Reads campaign_20261103/output/torque_curves/<group>.csv (written by
fr_deliverables) and renders per-group figures to
campaign_20261103/output/figures/<group>.png + a per-figure alt-text file
(Ben's figure standard: Tol palette, Arial, 10 pt floor, CVD-safe
encoding = color AND linestyle AND marker, never hue alone).

Human target: solid black. Robot rigid: Tol blue #4477AA dashed, circle
markers. Robot compliant: Tol red #EE6677 dash-dot, square markers.
Run: D:/Anaconda/envs/myo/python.exe -I make_torque_figures.py
"""
import os
import glob

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
CURVES = os.path.normpath(os.path.join(
    "D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization",
    "Functional_Routing_20261027", "campaign_20261103",
    "output", "torque_curves"))
OUT = os.path.normpath(os.path.join(
    "D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization",
    "Functional_Routing_20261027", "campaign_20261103",
    "output", "figures_signed"))

TOL_BLUE = "#4477AA"
TOL_RED = "#EE6677"


def main():
    os.makedirs(OUT, exist_ok=True)
    files = sorted(glob.glob(os.path.join(CURVES, "*.csv")))
    for f in files:
        gname = os.path.splitext(os.path.basename(f))[0]
        deg, tgt, rig, comp = [], [], [], []
        with open(f, "r", encoding="utf-8") as fh:
            header = fh.readline()
            for line in fh:
                p = line.strip().split(",")
                if len(p) < 5:
                    continue
                deg.append(float(p[1]))
                tgt.append(float(p[2]))
                rig.append(float(p[3]))
                comp.append(float(p[4]))
        fig, ax = plt.subplots(figsize=(5.2, 3.2), dpi=150)
        ax.plot(deg, tgt, color="black", linestyle="-", linewidth=1.6,
                label="Human target (stock model)")
        ax.plot(deg, rig, color=TOL_BLUE, linestyle="--", linewidth=1.4,
                marker="o", markersize=4, markevery=max(1, len(deg) // 12),
                label="Robot rigid")
        ax.plot(deg, comp, color=TOL_RED, linestyle="-.", linewidth=1.4,
                marker="s", markersize=4, markevery=max(1, len(deg) // 12),
                label="Robot compliant (Xi0-Xi3)")
        ax.set_xlabel("Sweep coordinate (degrees)", fontsize=10)
        ax.set_ylabel("Torque about primary dof (N$\\cdot$m)", fontsize=10)
        ax.set_title(gname, fontsize=10)
        ax.tick_params(labelsize=9)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8, frameon=False)
        fig.tight_layout()
        png = os.path.join(OUT, gname + ".png")
        fig.savefig(png)
        plt.close(fig)
        # alt-text file per figure (figure standard)
        n = len(deg)
        meet_r = sum(1 for a, b in zip(rig, tgt) if abs(a) >= abs(b) - 1e-9)
        meet_c = sum(1 for a, b in zip(comp, tgt) if abs(a) >= abs(b) - 1e-9)
        alt = (f"Line chart for group {gname}: signed torque about the "
               f"primary degree of freedom across the sweep ({n} pose "
               f"cells). Human target curve (black solid) compared with "
               f"the optimized robot route, rigid branch (blue dashed, "
               f"circles; meets-or-exceeds magnitude at {meet_r} of {n} "
               f"cells) and compliant branch Xi0-Xi3 (red dash-dot, "
               f"squares; {meet_c} of {n} cells).")
        with open(os.path.join(OUT, gname + "_alttext.txt"), "w",
                  encoding="utf-8") as fh:
            fh.write(alt + "\n")
        print(f"{gname}: {n} cells, meet rigid {meet_r}/{n}, "
              f"compliant {meet_c}/{n}")
    print(f"figures written to {OUT}")


if __name__ == "__main__":
    main()
