"""One step of the right leg as a time line: rhythm and pattern onsets, foot landing and lift-off, joint extremes."""
import sys
from pathlib import Path
import mujoco
import numpy as np
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
prefix = Path(sys.argv[1]); lo = float(sys.argv[2]) if len(sys.argv) > 2 else 5.
mj = mujoco.MjModel.from_xml_path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml")
acts = [mj.actuator(k).name for k in range(mj.nu)]
q = {n: int(mj.joint(n).qposadr[0]) for n in ("hip_flexion_r", "knee_angle_r", "hip_flexion_l", "knee_angle_l")}
z = np.load(str(prefix) + ".neurons.npz", allow_pickle=False)
t, V, cells = z["t"].astype(float), z["voltage"].astype(float), [str(x) for x in z["cells"]]
al = np.load(str(prefix) + ".aligned.npz", allow_pickle=False)
tm, QP, C = al["t"].astype(float), al["qpos"].astype(float), al["ctrl"].astype(float)
asis = np.load(str(prefix) + ".assistance.npz", allow_pickle=False)
cols = list(asis["columns"]); S = asis["samples"]; ta = S[:, cols.index("t")]
print("time bases: neurons %.3f..%.3f (%d) | poses %.3f..%.3f (%d) | forces %.3f..%.3f (%d)" % (t[0], t[-1], len(t), tm[0], tm[-1], len(tm), ta[0], ta[-1], len(ta)))
def up(v, thr): return np.flatnonzero((v[:-1] <= thr) & (v[1:] > thr)) + 1
def first(name):
    v = V[:, cells.index(name)]; thr = .5 * (v.max() + v.min()); return t[up(v, thr)]
ev = []
for name in ("RG_E_r", "RG_F_r", "PF_KNEE-E_r", "PF_KNEE-F_r", "PF_HIP-E_r", "PF_HIP-F_r"):
    ev += [(x, name + " on") for x in first(name)]
fz = S[:, cols.index("right_vertical_GRF_N")]
for x in up(fz, 37.):
    if not fz[max(0, x - 60):x].any(): ev.append((ta[x], "RIGHT FOOT LANDS"))
for x in np.flatnonzero((fz[:-1] > 37.) & (fz[1:] <= 37.)) + 1:
    if fz[max(0, x - 120):x].mean() > .9: ev.append((ta[x], "right foot lifts"))
hip, knee = np.degrees(QP[:, q["hip_flexion_r"]]), np.degrees(QP[:, q["knee_angle_r"]])
w = (tm >= lo) & (tm < lo + 4.)
for i in np.flatnonzero(w)[1:-1]:
    if hip[i] >= hip[i - 1] and hip[i] > hip[i + 1]: ev.append((tm[i], "hip most flexed %.0f deg" % hip[i]))
    if knee[i] >= knee[i - 1] and knee[i] > knee[i + 1]: ev.append((tm[i], "knee most flexed %.0f deg" % knee[i]))
    if knee[i] <= knee[i - 1] and knee[i] < knee[i + 1] and knee[i] > -20: ev.append((tm[i], "knee straight %.0f deg" % knee[i]))
ev.sort()
print("one stride of the right leg, phase 0 = RG_E_r onset:")
base = None
for x, name in ev:
    if not (lo <= x < lo + 3.6): continue
    if name == "RG_E_r on" and base is None and x > lo + .2: base = x
    if base is not None:
        print("  %6.3f s  %+5.1f %%  %s" % (x, 100. * (x - base) / 1.754, name))
for mus in ("vas_int_r", "iliacus_r", "bifemsh_r", "semimem_r", "glut_max1_r"):
    v = C[:, acts.index(mus)]
    land = [ta[x] for x in up(fz, 37.) if (lo <= ta[x] < lo + 4.) and not fz[max(0, x - 60):x].any()]
    print("activation %-11s at 0.30, 0.20, 0.10 s before landing, at landing, 0.10 s after: %s" % (mus, "  ".join("%.2f" % np.mean([v[np.argmin(abs(tm - (L - d)))] for L in land]) for d in (.3, .2, .1, 0., -.1))))
