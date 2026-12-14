"""Joint timing of an in-air coupled trial against the human reference, with the rhythm cell as phase zero.

    D:\\Anaconda\\envs\\myo\\python.exe air_overlay.py <reference npz> <trial prefix> [trial prefix ...]

Phase 0 = onset of the right extensor rhythm cell (the coupled trials put touchdown 1 % after it). Every complete right
cycle between 8 and 16 s is resampled to 100 phase bins and averaged. Prints the averaged hip, knee and ankle angles
every 5 % (hip positive = flexed, knee negative = flexed, ankle positive = dorsiflexed), then the events: hip most flexed
and most extended, knee most flexed, knee and hip and ankle at phase 0. Human values come from the reference file.
"""
import sys
from pathlib import Path
import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
ref = np.load(sys.argv[1], allow_pickle=False)
mj = mujoco.MjModel.from_xml_path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml")
Q = {j: int(mj.joint(n).qposadr[0]) for j, n in (("hip", "hip_flexion_r"), ("knee", "knee_angle_r"), ("ankle", "ankle_angle_r"))}
R = {j: np.rad2deg(np.asarray(ref["r_" + j], float).reshape(-1)) for j in Q}
print("human  hip   " + " ".join(f"{v:5.0f}" for v in R["hip"][::5]))
print("human  knee  " + " ".join(f"{v:5.0f}" for v in R["knee"][::5]))
print("human  ankle " + " ".join(f"{v:5.0f}" for v in R["ankle"][::5]))
print(f"human: hip most flexed {R['hip'].max():.0f} at {R['hip'].argmax()} %, most extended {R['hip'].min():.0f} at {R['hip'].argmin()} %; "
      f"knee most flexed {R['knee'].min():.0f} at {R['knee'].argmin()} %; at phase 0: hip {R['hip'][0]:.0f}, knee {R['knee'][0]:.0f}, ankle {R['ankle'][0]:.0f}")
for prefix in sys.argv[2:]:
    a, n = np.load(prefix + ".aligned.npz"), np.load(prefix + ".neurons.npz")
    names = [str(x) for x in n["cells"]]
    v = n["voltage"][:, names.index("RG_E_r")]
    tn = np.arange(len(v)) * .002
    keep = tn >= 1.
    thr = .5 * (v[keep].max() + v[keep].min())
    on = np.flatnonzero((v[:-1] <= thr) & (v[1:] > thr)) * .002 + .002
    on = on[on >= 8.]
    if len(on) < 3:
        print(f"{Path(prefix).parent.name}: only {len(on)} rhythm cycles after 8 s; rhythm range {v[keep].min():.1f}..{v[keep].max():.1f} mV")
        continue
    t = a["t"]
    prof = {j: np.zeros(100) for j in Q}
    for a0 in on[:-1]:
        T = on[list(on).index(a0) + 1] - a0
        ph = (t - a0) / T * 100.
        m = (ph >= 0) & (ph < 100.)
        for j in Q:
            prof[j] += np.interp(np.arange(100) + .5, ph[m], np.rad2deg(a["qpos"][m, Q[j]]), left=0., right=0.) / len(on[:-1])
    name = Path(prefix).parent.name
    for j, label in (("hip", "hip  "), ("knee", "knee "), ("ankle", "ankle")):
        print(f"{name:12s} {label} " + " ".join(f"{x:5.0f}" for x in prof[j][::5]))
    hip, knee, ank = prof["hip"], prof["knee"], prof["ankle"]
    print(f"{name:12s} period {np.mean(np.diff(on)):.3f} s; hip most flexed {hip.max():.0f} at {hip.argmax()} %, most extended {hip.min():.0f} at {hip.argmin()} %; "
          f"knee most flexed {knee.min():.0f} at {knee.argmin()} %, most extended {knee.max():.0f} at {knee.argmax()} %; "
          f"at phase 0: hip {hip[0]:.0f}, knee {knee[0]:.0f}, ankle {ank[0]:.0f}; ranges hip {hip.max() - hip.min():.0f}, knee {knee.max() - knee.min():.0f}, ankle {ank.max() - ank.min():.0f}")
