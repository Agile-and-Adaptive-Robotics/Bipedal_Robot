"""One line per ground trial: score, stepping, touchdown pose, ranges, support.

    D:\\Anaconda\\envs\\myo\\python.exe ground_table.py <trial name> [trial name ...]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "combo"))
import groundscore as G  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
print("human: step 640 mm, cycle 1.715 s, stance 60 %; hip 33 flexed and knee -12 at touchdown; ranges hip 58, knee 65")
for name in sys.argv[1:]:
    o = G.measure(str(HERE / name / "config"))
    try:
        a = np.load(str(HERE / name / "config.assistance.npz"), allow_pickle=False)
        cols = list(a["columns"])
        support = {c: round(float(np.mean(a["samples"][2000:, cols.index(c)])), 1) for c in ("spring_support_N", "lift_support_N", "explicit_support_N") if c in cols}
        bw = round(float(a["samples"][:, cols.index("right_vertical_GRF_N")].max() + a["samples"][:, cols.index("left_vertical_GRF_N")].max()), 0)
    except Exception:  # noqa: BLE001
        support, bw = {}, 0
    f = lambda v, n=1: "-" if v is None else f"{v:.{n}f}"  # noqa: E731
    print(f"{name:20s} score {G.score(o):6.1f} | accepted {o.get('accepted')} swings {o.get('swings')} failed {o.get('failed', '')} | travel {f(o.get('travel_m'), 2)} m, "
          f"step {f(G.mean(o, 'steplen_'), 0)} mm, cycle {f(o.get('period_r'), 2)} s, duty {f(o.get('duty_r'), 2)} | at touchdown: hip {f(G.mean(o, 'hipland_'), 0)}, "
          f"knee {f(G.mean(o, 'kneeland_'), 0)}, toe {f(G.mean(o, 'reach_'), 0)} mm | ranges hip {f((o.get('hip_flexion_r_max') or 0) - (o.get('hip_flexion_r_min') or 0), 0)}, "
          f"knee {f((o.get('knee_angle_r_max') or 0) - (o.get('knee_angle_r_min') or 0), 0)} | lean {f(o.get('lean_deg'), 0)}, pelvis drop {f(o.get('pelvis_z_mm'), 0)} mm | support {support} | peak foot force {bw:.0f} N")
