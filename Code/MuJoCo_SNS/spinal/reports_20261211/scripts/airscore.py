"""Joint timing of an in-air coupled trial against the human swing, and its score. Smaller is better.

Phase 0 = onset of the right extensor rhythm cell (the coupled trials put touchdown 1 % after it). Every complete right
cycle between 8 and 16 s is resampled to 100 phase bins and averaged. Hip angle positive = flexed, knee negative when
flexed, ankle positive = dorsiflexed. Human values are from the reference file (Ong 0.75 m/s).
"""
from pathlib import Path
import mujoco
import numpy as np

MJ = r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml"
Q = None
HUMAN = dict(hip_flex_phase=80., hip_flex=38., hip_ext_phase=54., hip_ext=-20., knee_flex_phase=71., knee_flex=-71., hip0=33., knee0=-12.,
             hip_range=58., knee_range=65.)


def cols():
    global Q
    if Q is None:
        mj = mujoco.MjModel.from_xml_path(MJ)
        Q = {j: int(mj.joint(n).qposadr[0]) for j, n in (("hip", "hip_flexion_r"), ("knee", "knee_angle_r"), ("ankle", "ankle_angle_r"))}
    return Q


def measure(prefix):
    """Measurements of one trial; None when the rhythm has fewer than three cycles after 8 s."""
    a, n = np.load(prefix + ".aligned.npz"), np.load(prefix + ".neurons.npz")
    names = [str(x) for x in n["cells"]]
    v = n["voltage"][:, names.index("RG_E_r")]
    tn = np.arange(len(v)) * .002
    keep = tn >= 1.
    thr = .5 * (v[keep].max() + v[keep].min())
    on = np.flatnonzero((v[:-1] <= thr) & (v[1:] > thr)) * .002 + .002
    on = on[on >= 8.]
    out = dict(cycles=int(len(on) - 1))
    if len(on) < 3:
        return out
    t = a["t"]
    prof = {j: np.zeros(100) for j in cols()}
    for k, a0 in enumerate(on[:-1]):
        T = on[k + 1] - a0
        ph = (t - a0) / T * 100.
        m = (ph >= 0) & (ph < 100.)
        for j in cols():
            prof[j] += np.interp(np.arange(100) + .5, ph[m], np.rad2deg(a["qpos"][m, cols()[j]]), left=0., right=0.) / (len(on) - 1)
    hip, knee, ank = prof["hip"], prof["knee"], prof["ankle"]
    per = np.diff(on)
    out.update(period=float(np.mean(per)), spread=float(100. * (per.max() - per.min()) / per.mean()),
               hip_flex_phase=float(hip.argmax()), hip_flex=float(hip.max()), hip_ext_phase=float(hip.argmin()), hip_ext=float(hip.min()),
               knee_flex_phase=float(knee.argmin()), knee_flex=float(knee.min()), knee_max=float(knee.max()),
               hip0=float(hip[0]), knee0=float(knee[0]), ankle0=float(ank[0]),
               hip_range=float(hip.max() - hip.min()), knee_range=float(knee.max() - knee.min()), ankle_range=float(ank.max() - ank.min()))
    return out


def parts(o):
    if o is None or o.get("cycles", 0) < 3:
        return None
    p = {k + "_phase" if k.endswith("phase") else k: abs(o[k] - v) / (4. if k.endswith("phase") else 2.) for k, v in HUMAN.items()}
    p["irregular"] = 20. if o["spread"] > 5. else 0.
    return p


def score(o):
    p = parts(o)
    return 500. if p is None else float(sum(p.values()))


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    print("human:", HUMAN)
    for x in sys.argv[1:]:
        o = measure(x)
        print(Path(x).parent.name, {k: round(v, 1) for k, v in o.items()}, "score", round(score(o), 1))
