"""Joint angles of three coupled models over one right-leg stride, against the human walking reference at 0.75 m/s.

Plots saved recordings only; no simulation. Right leg. Phase zero is the loading onset of the right foot,
100 the next loading onset. Each model curve is the mean of its complete strides, the band their range.

Loading onset = upward crossing of the model's load threshold. Where the foot load bounces within stance
(the W2L trial), the onset is searched only inside the window around each right extensor
rhythm-generator burst, so one loading is found per rhythm cycle.

    D:\\Anaconda\\envs\\myo\\python.exe -W ignore fig_model_overlay.py <out folder>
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

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
REF = Path(r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\gait_refs\ong_speed_075.npz")
L4 = Path(r"D:\temp\biw2l_lumbar_campaign_dec10\coupled\runs\ground_q05_on")
W2L = Path(r"D:\temp\zcode_dissertation_review\session_20261122\replay9_w2l\panel_control.npz")
CAD = Path(r"D:\Users\Ben Bolen\CAD3DOF_20261102\contact_handover_20261103\runs\clearance77p5_damped.npz")


def onsets_plain(t, load, thr, merge):
    edges = np.flatnonzero((load[1:] > thr) & (load[:-1] <= thr)) + 1
    prim = []
    for x in edges:
        if not prim or (t[x] - t[prim[-1]]) > merge:
            prim.append(int(x))
    return np.array(prim, dtype=int)


def onsets_anchored(t, load, thr, rg, win):
    """One loading onset per right extensor rhythm burst: first upward crossing inside the burst's window."""
    r = onsets_plain(t, rg, 0.0, 0.5)
    r = r[(t[r] >= win[0] - 2.0) & (t[r] <= win[1] + 2.0)]
    found = []
    edges = np.flatnonzero((load[1:] > thr) & (load[:-1] <= thr)) + 1
    for a, b in zip(r[:-1], r[1:]):
        T = t[b] - t[a]
        m = (t[edges] >= t[a] - 0.3 * T) & (t[edges] < t[a] + 0.7 * T)
        if m.any():
            found.append(int(edges[m][0]))
    return np.array(found, dtype=int), np.diff(t[r])


def strides(t, hip, knee, ankle, on, lo=0.5, hi=2.0):
    keep, dur = [], []
    for a, b in zip(on[:-1], on[1:]):
        T = t[b] - t[a]
        if lo <= T <= hi:
            ph = np.linspace(t[a], t[b], 100)
            keep.append([np.interp(ph, t, x) for x in (hip, knee, ankle)])
            dur.append(T)
    return (np.array(keep) if keep else None), dur


models, record = [], []
# 2. BiW2Lvar+ Stage 4 (lumbar controller)
mj = mujoco.MjModel.from_binary_path(str(L4 / "model.mjb"))
adr = {j: int(mj.joint(n).qposadr[0]) for j, n in (("hip", "hip_flexion_r"), ("knee", "knee_angle_r"), ("ankle", "ankle_angle_r"))}
n = np.load(L4 / "config.npz"); s = np.load(L4 / "config.assistance.npz")
t = n["t"].astype(float); q = np.degrees(n["qfull"].astype(float))
cols = [str(x) for x in s["columns"]]; ts = s["samples"][:, cols.index("t")].astype(float)
load = np.interp(t, ts, s["samples"][:, cols.index("right_vertical_GRF_N")].astype(float))
on = onsets_plain(t, load, 50.0, 0.5)
on = on[(t[on] >= 5.0) & (t[on] < 13.0)]
st, dur = strides(t, q[:, adr["hip"]], -q[:, adr["knee"]], q[:, adr["ankle"]], on)
models.append(("BiW2Lvar+\nStage 4", st, fs.GREEN, fs.GREEN))
print("BiW2Lvar+ Stage 4: loading onsets %s; %d strides, mean %.3f s" % (np.round(t[on], 2).tolist(), len(dur), np.mean(dur)))
record.append(dict(model="BiW2Lvar+, Stage 4", file=str(L4 / "config.npz"), threshold_N=50, onset_rule="plain, 0.5 s merge", window_s=[5, 13], strides=len(dur), mean_stride_s=float(np.mean(dur))))
# 3. W2L robot model, intact
z = np.load(W2L)
t = z["t"].astype(float); q = -z["q"].astype(float)       # runner convention: flexion positive
on, per = onsets_anchored(t, z["heelF"][:, 1].astype(float), 20.0, z["rgE"][:, 1].astype(float), (4.5, 30.0))
st, dur = strides(t, q[:, 3], q[:, 4], q[:, 5], on, lo=0.5, hi=2.2)
models.append(("W2L robot\nintact", st, "#D55E00", fs.GRAY))
print("W2L robot: rhythm period %.3f s; %d loading onsets; %d strides, mean %.3f s" % (per.mean(), len(on), len(dur), np.mean(dur)))
record.append(dict(model="W2L robot model, intact", file=str(W2L), threshold_N=20, onset_rule="rhythm-anchored", window_s=[4.5, 30], strides=len(dur), mean_stride_s=float(np.mean(dur)), note="ankle drawn in native coordinate; sign convention not verified"))
# 4. AARL biped
meta = json.loads(CAD.with_suffix(".json").read_text(encoding="utf-8"))
mjc = mujoco.MjModel.from_xml_path(meta["model_path"])
d0 = mujoco.MjData(mjc); d0.qpos[:] = 0; mujoco.mj_kinematics(mjc, d0)
jank = mujoco.mj_name2id(mjc, mujoco.mjtObj.mjOBJ_JOINT, "ankle_sagittal_r")
axis_sign = float(np.sign(d0.xaxis[jank][2]))
jhip = mujoco.mj_name2id(mjc, mujoco.mjtObj.mjOBJ_JOINT, "thigh_r_joint")
z = np.load(CAD)
t = z["time"].astype(float)
quat = z["qpos"][:, int(mjc.jnt_qposadr[jhip]):int(mjc.jnt_qposadr[jhip]) + 4].astype(float)
hip = np.degrees(2 * np.arctan2(quat[:, 3], quat[:, 0]))          # rotation about x, as the controller sets it
knee = -np.degrees(z["knee_coordinate"][:, 0].astype(float))       # flexion positive
ank = np.degrees(z["qpos"][:, int(mjc.jnt_qposadr[jank])].astype(float)) * axis_sign
load = z["contact_loads"].astype(float).sum(axis=2)[:, 0]
on = onsets_plain(t, load, 15.0, 0.3)
on = on[(t[on] >= 16.0) & (t[on] < 28.0)]
st, dur = strides(t, hip, knee, ank, on, lo=0.6, hi=2.5)
models.append(("AARL biped\npneumatic", st, "#AA4499", "#AA4499"))
print("AARL biped: %d strides, mean %.3f s; hip %.1f..%.1f, knee %.1f..%.1f, ankle %.1f..%.1f" % (
    len(dur), np.mean(dur), hip[t >= 16].min(), hip[t >= 16].max(), knee[t >= 16].min(), knee[t >= 16].max(), ank[t >= 16].min(), ank[t >= 16].max()))
record.append(dict(model="AARL biped", file=str(CAD), threshold_N=15, onset_rule="plain, 0.3 s merge", window_s=[16, 28], strides=len(dur), mean_stride_s=float(np.mean(dur)), ankle_axis_sign=axis_sign))
for r in record:
    r["sha256_16"] = hashlib.sha256(Path(r["file"]).read_bytes()).hexdigest()[:16]

ref = np.load(REF)
R = np.stack([ref["r_hip"], -ref["r_knee"], ref["r_ankle"]])      # knee as flexion, positive
assert R.shape[1] == 100
ph = np.linspace(0, 100, 100)
duty = float(ref["duty_r"]) * 100
fs.setup()
fig, axes = plt.subplots(3, 3, figsize=(fs.WIDE, 4.3), sharex=True, sharey="row")
fig.subplots_adjust(left=0.14, right=0.995, bottom=0.135, top=0.845, wspace=0.10, hspace=0.26)
for i, (ylab, lo, hi, ticks) in enumerate((("Hip flexion\n(deg)", -45, 90, [-25, 0, 25, 50, 75]), ("Knee flexion\n(deg)", -15, 100, [0, 25, 50, 75]), ("Ankle angle\n(deg)", -30, 50, [-20, 0, 20, 40]))):
    for j, (title, st, col, col_ankle) in enumerate(models):
        ax = axes[i, j]
        ax.axvspan(0, duty, color="#000000", alpha=0.06, lw=0)
        if st is not None:
            m = st[:, i, :]
            c = col_ankle if i == 2 else col
            ax.fill_between(ph, m.min(axis=0), m.max(axis=0), color=c, alpha=0.22, lw=0)
            ax.plot(ph, m.mean(axis=0), color=c, lw=1.4, zorder=3)
        ax.plot(ph, R[i], color=fs.BLACK, lw=1.2, ls=fs.DASHED, zorder=4)
        ax.set_ylim(lo, hi); ax.set_yticks(ticks); ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100])
        if i == 2:
            ax.set_xticklabels(["0", "50", "100"], ha="center")
            ax.get_xticklabels()[0].set_ha("left")
            ax.get_xticklabels()[2].set_ha("right")
        if i == 0:
            ax.set_title(title, fontsize=10, pad=4, linespacing=1.05)
        if j == 0:
            ax.set_ylabel(ylab)
        if i == 2:
            ax.set_xlabel("Stride from right-foot loading (percent)", labelpad=2)
fig.text(0.012, 0.972, "Right leg over one stride. Dashed black: human walking at 0.75 m/s.", fontsize=10, va="center")
fig.text(0.012, 0.928, "Shaded: human stance, 0 to 60 percent. Line: model's mean stride; band: its range.", fontsize=10, va="center")
fs.letters(fig, axes[:, 0])
fs.save(fig, "app_model_kinematic_overlay", out)
(out / "app_model_kinematic_overlay_sources.json").write_text(json.dumps(dict(reference=str(REF), models=record), indent=1), encoding="utf-8")
print("saved to", out)
