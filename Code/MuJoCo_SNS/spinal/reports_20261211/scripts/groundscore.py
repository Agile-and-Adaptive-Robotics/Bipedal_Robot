"""Ground-trial measurements and score against the human walking benchmark. Smaller is better.

Builds on measure.py (travel, step length, reach, touchdown pose, ranges, acceptance). Human benchmark: Ong 0.75 m/s,
cycle 1.715 s, step 0.64 m, stance 60 % of the cycle; hip 33 deg flexed and knee 12 deg bent at touchdown; ranges
hip 58 deg and knee 65 deg.
"""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import measure as M  # noqa: E402


def mean(o, prefix):
    v = [o[k] for k in o if k.startswith(prefix) and o.get(k) is not None]
    return float(np.mean(v)) if v else None


def measure(prefix):
    o = M.measure(Path(prefix))
    try:
        a = np.load(str(prefix) + ".assistance.npz", allow_pickle=False)
        cols, S = list(a["columns"]), a["samples"]
        t = S[:, cols.index("t")] if "t" in cols else np.arange(len(S)) * .002
        fz = S[:, cols.index("right_vertical_GRF_N")]
        on = fz > 37.
        land = np.flatnonzero(on[1:] & ~on[:-1]) + 1
        land = [i for i in land if 5. <= t[i] < 13. and not on[max(0, i - 60):i].any()]
        if len(land) > 1:
            o["period_r"] = float(np.mean(np.diff(t[land])))
    except Exception as exc:  # noqa: BLE001
        o["error2"] = repr(exc)[:120]
    return o


def parts(o):
    reach, hip, knee = mean(o, "reach_"), mean(o, "hipland_"), mean(o, "kneeland_")
    if reach is None or hip is None or knee is None:
        return None
    hr = (o.get("hip_flexion_r_max") or 0) - (o.get("hip_flexion_r_min") or 0)
    kr = (o.get("knee_angle_r_max") or 0) - (o.get("knee_angle_r_min") or 0)
    try:
        swings = [int(x) for x in str(o.get("swings")).split("/")]
        few = max(0, 3 - min(swings)) if len(swings) == 2 else 3
    except ValueError:
        few = 3
    step = mean(o, "steplen_") or 0.
    duty = o.get("duty_r")
    period = o.get("period_r")
    return dict(reach=max(0., 300. - reach) / 10., hip=abs(hip - 33.) / 2., knee=max(0., -15. - knee) / 2.,
                step=max(0., 640. - step) / 20., hip_range=max(0., 58. - hr) / 2., knee_range=max(0., 65. - kr) / 2.,
                duty=40. * abs(duty - .6) if duty else 20., period=20. * abs(period - 1.715) if period else 20.,
                swings=60. * few, lean=4. * max(0., abs(o.get("lean_deg") or 0) - 35.), accepted=-20. if o.get("accepted") else 0.)


def score(o):
    p = parts(o)
    return 500. if p is None else float(sum(p.values()))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    for x in sys.argv[1:]:
        o = measure(x)
        print(Path(x).parent.name, "score", round(score(o), 1), {k: (round(v, 2) if isinstance(v, float) else v) for k, v in o.items() if k != "foot"})
