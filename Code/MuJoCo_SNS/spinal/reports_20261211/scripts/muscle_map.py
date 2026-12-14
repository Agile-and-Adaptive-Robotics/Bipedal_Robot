"""Command against activation against force for the recorded muscles.

    D:\\Anaconda\\python.exe muscle_map.py <trial name> <time s> [trial name> <time s> ...]

Prints, at one instant of a trial: for each muscle, the recorded command, the recorded activation, and the recorded
force, for the trunk muscles and the large leg muscles. Also prints the largest activation each trunk muscle reaches
in the whole trial.
"""
import sys
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent.parent / "combo" / "runs"
SHOW = ("ercspn_r", "ercspn_l", "intobl_r", "extobl_r", "psoas_r", "iliacus_r", "glut_max1_r", "rect_fem_r", "vas_int_r", "bifemsh_r", "soleus_r", "tib_ant_r", "med_gas_r")
args = sys.argv[1:]
for name, tt in zip(args[0::2], args[1::2]):
    a = np.load(str(HERE / name / "config.aligned.npz"), allow_pickle=False)
    import mujoco
    m = mujoco.MjModel.from_binary_path(str(HERE / name / "model.mjb"))
    allnames = [mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_ACTUATOR, i) for i in range(m.nu)]
    k = int(np.argmax(a["t"] >= float(tt)))
    print(f"\n{name} at {tt} s: muscle, command, activation, force, force per unit activation at full length (gain), command-to-activation ratio")
    for s in SHOW:
        i = allnames.index(s)
        print(f"  {s:11s} command {a['ctrl'][k, i]:5.2f} activation {a['act'][k, i]:5.2f} force {a['force'][k, i]:8.1f} N, maximum force {m.actuator_gainprm[i][2]:7.1f} N, "
              f"largest activation in the trial {a['act'][:, i].max():.2f}, largest command {a['ctrl'][:, i].max():.2f}")
