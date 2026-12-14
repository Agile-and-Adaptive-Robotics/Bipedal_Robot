"""Pelvis tilt and trunk angle: human walking references against the trials.

    D:\\Anaconda\\envs\\myo\\python.exe tilt_ref.py <trial name> [trial name ...]

References: the Ong predictive walking results at each speed (the raw state files keep every model coordinate).
Trials: recorded coordinates after 4 s. Angles in degrees as the model defines them; for both joints a larger value
tilts the trunk backward.
"""
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
SPEEDS = Path(r"D:\temp\gait_lib_staging\downloads\results-speeds\SpecifiedSpeeds")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"


def read_sto(path):
    lines = Path(path).read_text(encoding="utf-8", errors="ignore").splitlines()
    end = next(i for i, ln in enumerate(lines) if ln.strip() == "endheader")
    names = lines[end + 1].split()
    rows = [[float(v) for v in ln.split()] for ln in lines[end + 2:] if ln.strip()]
    return np.asarray(rows), names


print("Human references (Ong predictive walking), second half of each run:")
for d in sorted(SPEEDS.glob("*")):
    st = sorted(d.glob("*_states.sto")) or sorted(d.glob("states.sto"))
    if not st:
        continue
    data, names = read_sto(st[0])
    k = data[:, 0] >= data[:, 0].max() / 2
    row = []
    for j in ("pelvis_tilt", "lumbar_extension", "hip_flexion_r", "knee_angle_r"):
        if j in names:
            v = np.degrees(data[k, names.index(j)])
            row.append(f"{j} mean {v.mean():6.1f} ({v.min():6.1f} to {v.max():6.1f})")
    print(f"  {d.name:28s} " + " | ".join(row))
print("\nTrials (after 4 s):")
mj = mujoco.MjModel.from_xml_path(r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml")
adr = {n: int(mj.joint(n).qposadr[0]) for n in ("pelvis_tilt", "lumbar_extension", "hip_flexion_r", "knee_angle_r")}
for name in sys.argv[1:]:
    a = np.load(str(HERE / name / "config.aligned.npz"), allow_pickle=False)
    k = a["t"] >= 4.0
    row = []
    for j, i in adr.items():
        v = np.degrees(a["qpos"][k, i])
        row.append(f"{j} mean {v.mean():6.1f} ({v.min():6.1f} to {v.max():6.1f})")
    print(f"  {name:28s} " + " | ".join(row))
