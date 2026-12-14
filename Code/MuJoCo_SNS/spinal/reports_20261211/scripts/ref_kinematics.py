"""Fourier content and number of flexion peaks per stride in the reference human kinematics, and in one trial.

    D:\Anaconda\envs\myo\python.exe ref_kinematics.py [trial prefix]

Each reference stride (100 samples) is resampled to 200 points; A1, A2, A3 are the amplitudes of the first three
harmonics in degrees. Peaks = number of local maxima of the angle per stride after a light smoothing.
"""
import sys
from pathlib import Path
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
REF = Path(r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\gait_refs")


def harm(x, n=200):
    x = np.asarray(x, float)
    ph = np.linspace(0, 1, len(x), endpoint=False)
    y = np.interp(np.linspace(0, 1, n, endpoint=False), ph, x, period=1.)
    F = np.abs(np.fft.rfft(y)) / n * 2
    return F[1], F[2], F[3]


def peaks(x):
    k = np.convolve(np.r_[x[-3:], x, x[:3]], np.ones(5) / 5, mode="same")[3:-3]
    d = np.diff(np.r_[k, k[0]])
    return int(np.sum((d[:-1] > 0) & (d[1:] <= 0)))


def describe(x):
    x = np.asarray(x, float)
    a1, a2, a3 = harm(x)
    return a1, a2, a3, peaks(x), float(np.ptp(x))


rows = {}
for f in sorted(REF.glob("*.npz")):
    z = np.load(f, allow_pickle=False)
    fam = "ong walk" if f.name.startswith("ong") and "run" not in f.name else "arnold run" if f.name.startswith("arnold") else "falisse" if f.name.startswith("falisse") else "other"
    for side in ("r", "l"):
        for jn in ("hip", "knee", "ankle"):
            k = f"{side}_{jn}"
            if k not in z.files:
                continue
            v = z[k]
            v = np.asarray(v, float)
            if v.ndim > 1:
                v = v.reshape(-1) if v.shape[1] != 3 else v[:, 1]
            if len(v) < 20:
                continue
            rows.setdefault((fam, jn), []).append(describe(v))
print("Reference library: amplitude of harmonic 1, 2, 3 (deg), mean ratio A2/A1, angle maxima per stride, range (deg) - mean over strides")
print(f"{'family':12s} {'joint':7s} {'strides':>7s} {'A1':>6s} {'A2':>6s} {'A3':>6s} {'A2/A1':>6s} {'peaks':>6s} {'range':>6s}")
for (fam, jn), v in sorted(rows.items()):
    a = np.array(v)
    print(f"{fam:12s} {jn:7s} {len(a):7d} {a[:,0].mean():6.1f} {a[:,1].mean():6.1f} {a[:,2].mean():6.1f} {np.mean(a[:,1]/np.maximum(a[:,0],1e-6)):6.2f} {a[:,3].mean():6.2f} {a[:,4].mean():6.1f}")
# the slow walking references separately
print("\nOng walking by speed, right leg: A1, A2, ratio A2/A1, peaks")
for f in sorted(REF.glob("ong*.npz")):
    z = np.load(f, allow_pickle=False)
    if "r_knee" not in z.files or "Init200" in f.name:
        continue
    a1, a2, a3, pk, rng = describe(np.asarray(z["r_knee"], float).reshape(-1))
    h1, h2, _, hpk, hrng = describe(np.asarray(z["r_hip"], float).reshape(-1))
    n1, n2, _, npk, nrng = describe(np.asarray(z["r_ankle"], float).reshape(-1))
    print(f"  {f.stem:28s} hip A1 {h1:5.1f} A2 {h2:4.1f} ratio {h2/max(h1,1e-6):4.2f} peaks {hpk} range {hrng:4.0f} | knee A1 {a1:5.1f} A2 {a2:5.1f} ratio {a2/max(a1,1e-6):4.2f} peaks {pk} range {rng:4.0f} | ankle A1 {n1:5.1f} A2 {n2:5.1f} ratio {n2/max(n1,1e-6):4.2f} peaks {npk} range {nrng:4.0f}")
# knee shape of one walking reference
f = REF / "ong_speed_0p75.npz"
if not f.exists():
    f = [p for p in sorted(REF.glob("ong*.npz")) if "0p75" in p.name or "0.75" in p.name]
    f = f[0] if f else None
if f:
    z = np.load(f, allow_pickle=False)
    k = np.asarray(z["r_knee"], float).reshape(-1); h = np.asarray(z["r_hip"], float).reshape(-1); an = np.asarray(z["r_ankle"], float).reshape(-1)
    print(f"\n{f.stem}: right knee, hip, ankle every 5 % of the stride (phase 0 = loading onset); knee flexion negative")
    for i in range(0, len(k), max(1, len(k) // 20)):
        print(f"  {100*i/len(k):3.0f} %  knee {k[i]:6.1f}  hip {h[i]:6.1f}  ankle {an[i]:6.1f}")
if len(sys.argv) > 1:
    import mujoco
    mj = mujoco.MjModel.from_xml_path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml")
    q = {n: int(mj.joint(n).qposadr[0]) for n in ("hip_flexion_r", "knee_angle_r", "ankle_angle_r")}
    al = np.load(sys.argv[1] + ".aligned.npz", allow_pickle=False)
    tm, QP = al["t"].astype(float), al["qpos"].astype(float)
    T = 1.754
    print(f"\ntrial {Path(sys.argv[1]).parent.name}: cycles of {T} s, right leg, 5 to 13 s")
    for name, key in (("hip", "hip_flexion_r"), ("knee", "knee_angle_r"), ("ankle", "ankle_angle_r")):
        v = np.degrees(QP[:, q[key]]); res = []
        t0 = tm[0]
        while t0 + T < tm[-1]:
            w = (tm >= max(t0, 5.)) & (tm < t0 + T)
            if t0 >= 5. and w.sum() > 50:
                res.append(describe(v[w]))
            t0 += T
        a = np.array(res)
        print(f"  {name:6s} {len(a)} cycles: A1 {a[:,0].mean():5.1f} A2 {a[:,1].mean():5.1f} A3 {a[:,2].mean():4.1f} A2/A1 {np.mean(a[:,1]/np.maximum(a[:,0],1e-6)):4.2f} peaks {a[:,3].mean():4.1f} range {a[:,4].mean():5.1f}")
