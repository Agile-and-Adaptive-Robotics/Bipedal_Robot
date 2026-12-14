"""Band activity of each displayed cell in the layer-control recordings, to word the alt text from data.

    D:\\Anaconda\\python.exe -I -W ignore layer_band.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
S = Path(r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\reports_20261028_publication_flow")
NAMES = ["RG_HC_ext", "RG_HC_flx", "RG_IN_ext", "RG_IN_flx", "PF_hip_HC_ext", "PF_hip_HC_flx", "PF_ka_HC_ext",
         "PF_ka_HC_flx", "PF_hip_IN_ext", "PF_hip_IN_flx", "PF_ka_IN_ext", "PF_ka_IN_flx", "MN_hip_ext", "MN_hip_flx"]
COL = {n: i for i, n in enumerate(NAMES)}
base = np.load(S / "stimulus_long_controls" / "baseline.npz")
t = base["t"]


def res(folder):
    return {r["condition"]: r for r in json.loads((S / folder / "stimulus_results.json").read_text(encoding="utf-8"))}


cases = [("PF 1 s", "stimulus_controls", "PF_plus50_1"), ("RG 3.876 s", "stimulus_long_controls", "RG_plus50_2cycles"),
         ("PF 3.876 s", "stimulus_long_controls", "PF_plus50_2cycles"), ("MN 3.876 s", "stimulus_long_controls", "MNflex_minus500_2cycles")]
CELLS = ["RG_HC_ext", "RG_HC_flx", "PF_hip_HC_ext", "PF_hip_HC_flx", "PF_ka_HC_ext", "PF_ka_HC_flx", "MN_hip_ext", "MN_hip_flx"]
THR = {"RG": -20.0, "PF": -20.0, "MN": -60.0}
print("fraction of samples above threshold inside the current band (baseline / trial), and min..max in the band")
for title, folder, cond in cases:
    z = np.load(S / folder / (cond + ".npz"))
    r = res(folder)[cond]
    w = (t >= r["start_s"]) & (t <= r["start_s"] + r["duration_s"])
    print("==", title, "band %.3f to %.3f s" % (t[w][0], t[w][-1]))
    for c in CELLS:
        k = COL[c]
        thr = THR[c[:2]]
        print("   %-14s active %.2f / %.2f   band voltage trial %6.1f..%6.1f   baseline %6.1f..%6.1f" % (
            c, (base["V"][w, k] > thr).mean(), (z["V"][w, k] > thr).mean(), z["V"][w, k].min(), z["V"][w, k].max(),
            base["V"][w, k].min(), base["V"][w, k].max()))
