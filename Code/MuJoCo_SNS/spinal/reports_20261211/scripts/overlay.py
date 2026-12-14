"""Joint events of trial strides against the human reference, as phases of the step cycle.

    D:\\Anaconda\\envs\\myo\\python.exe overlay.py <reference npz> <trial prefix> [trial prefix ...] [--table]

Phase 0 = loading onset of the right foot, 100 = its next loading onset. Reference: Ong 0.75 m/s, right leg.
Trial: every complete right stride between 5 and 13 s resampled to 100 points and averaged.
Events: most flexed and most extended hip (hip angle positive = flexed), most flexed and most extended knee
(knee angle negative = flexed), ankle peak dorsiflexion and peak plantarflexion (positive = dorsiflexion).
Timing error = trial phase minus reference phase in percent of the stride (positive = later than the human).
"""
import sys
from pathlib import Path
import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
TABLE = "--table" in sys.argv
args = [a for a in sys.argv[1:] if a != "--table"]
ref = np.load(args[0], allow_pickle=False)
mj = mujoco.MjModel.from_xml_path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml")
Q = {j: int(mj.joint(n).qposadr[0]) for j, n in (("hip", "hip_flexion_r"), ("knee", "knee_angle_r"), ("ankle", "ankle_angle_r"))}
R = {j: np.asarray(ref["r_" + j], float).reshape(-1) for j in ("hip", "knee", "ankle")}
EVENTS = (("hip", "most flexed", "max"), ("hip", "most extended", "min"), ("knee", "most flexed", "min"), ("knee", "most extended", "max"),
          ("ankle", "peak dorsifl.", "max"), ("ankle", "peak plantarfl.", "min"))


def events(c):
    """Index, value and range of each event, read on the raw angles."""
    out = []
    for j, _, kind in EVENTS:
        x = c[("hip", "knee", "ankle").index(j)]
        i = int(np.argmax(x) if kind == "max" else np.argmin(x))
        out.append((i, x[i], float(np.ptp(x))))
    return out


def strides(prefix):
    al = np.load(str(prefix) + ".aligned.npz", allow_pickle=False)
    tm, QP = al["t"].astype(float), al["qpos"].astype(float)
    a = np.load(str(prefix) + ".assistance.npz", allow_pickle=False)
    cols = list(a["columns"]); S = a["samples"]; ta = S[:, cols.index("t")]
    fz = S[:, cols.index("right_vertical_GRF_N")]
    on = [x for x in np.flatnonzero((fz[:-1] <= 37.) & (fz[1:] > 37.)) + 1 if 5. <= ta[x] < 12.5 and not fz[max(0, x - 60):x].any()]
    out = []
    for x0, x1 in zip(on[:-1], on[1:]):
        ph = np.linspace(ta[x0], ta[x1], 100)
        if tm[0] <= ph[0] and tm[-1] >= ph[-1]:
            out.append([np.interp(ph, tm, QP[:, k]) for k in Q.values()])
    return np.degrees(np.mean(out, axis=0)) if out else None, len(out), [ta[x1] - ta[x0] for x0, x1 in zip(on[:-1], on[1:])]


refc = np.array([R[j] for j in ("hip", "knee", "ankle")])
if TABLE:
    print("phase   human hip knee ankle   (deg; hip positive flexed, knee negative flexed, ankle positive dorsiflexed; stance 0 to 60 %)")
    for i in range(0, 100, 5):
        print(f"{i:4d} %  {refc[0,i]:6.1f} {refc[1,i]:6.1f} {refc[2,i]:6.1f}")
print(f"{'':22s} " + " ".join(f"{e[1][:9]:>10s}" for e in EVENTS) + "   stride s  hip RoM  knee RoM  ankle RoM")


def line(name, c, T):
    e = events(c)
    return f"{name[:22]:22s} " + " ".join(f"{v:5.0f}@{i:3d}" for i, v, _ in e) + f"   {T:6.2f}   {e[0][2]:6.0f}   {e[2][2]:7.0f}   {e[4][2]:8.0f}"


print(line("human Ong 0.75 m/s", refc, float(ref["T_r"])))
re = [i for i, _, _ in events(refc)]
for pre in args[1:]:
    pre = Path(pre)
    c, n, T = strides(pre)
    if c is None:
        print(f"{pre.parent.name[:22]:22s} no complete stride"); continue
    e = events(c)
    err = " ".join(f"{EVENTS[k][0][:3]}{'+' if EVENTS[k][2]=='max' else '-'}{(i - re[k] + 50) % 100 - 50:+4.0f}" for k, (i, _, _) in enumerate(e))
    print(line(pre.parent.name, c, float(np.mean(T))) + f"   timing error vs human: {err}   ({n} strides)")
    if TABLE and len(args) == 2:
        print("phase   trial hip knee ankle")
        for i in range(0, 100, 5):
            print(f"{i:4d} %  {c[0,i]:6.1f} {c[1,i]:6.1f} {c[2,i]:6.1f}")
