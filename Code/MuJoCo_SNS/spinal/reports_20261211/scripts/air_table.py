"""One line per in-air trial: score, hip and knee timing against the human swing.

    D:\\Anaconda\\envs\\myo\\python.exe air_table.py <trial prefix> [trial prefix ...]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "combo"))
import airscore as A  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
print("human       | hip flexed 38 at 80 %, extended -20 at 54 %, at 0: 33, range 58 | knee bent -71 at 71 %, at 0: -12, range 65")
for x in sys.argv[1:]:
    o = A.measure(x)
    print(f"{Path(x).parent.name:12s} score {A.score(o):6.1f} | hip flexed {o.get('hip_flex', 0):5.1f} at {o.get('hip_flex_phase', -1):3.0f} %, extended {o.get('hip_ext', 0):6.1f} at {o.get('hip_ext_phase', -1):3.0f} %, "
          f"at 0: {o.get('hip0', 0):6.1f}, range {o.get('hip_range', 0):5.1f} | knee bent {o.get('knee_flex', 0):6.1f} at {o.get('knee_flex_phase', -1):3.0f} %, at 0: {o.get('knee0', 0):6.1f}, range {o.get('knee_range', 0):5.1f} "
          f"| ankle at 0: {o.get('ankle0', 0):5.1f}, range {o.get('ankle_range', 0):4.1f} | cycles {o.get('cycles')}, period {o.get('period', 0):.3f}")
