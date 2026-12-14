"""Print the compiled network's persistent-sodium parameters for a rhythm cell and a pattern cell, and drive membership."""
import sys
sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
from compile_network import *  # noqa: F401,F403,E402
import numpy as np
n, m, d = build(contra_fraction=.5, stage=1, hip_input=0.)
c = n.compiled
names = list(n.names)
idx = {x: i for i, x in enumerate(names)}
for cell in ("RG_E_r", "PF_KNEE-E_r", "PF_KNEE-F_r", "PF_HIP-F_r", "PF_BI_JOINT_RECT_r", "MN_vas_int_r", "MN_iliacus_r", "PF_IN_KNEE-E_r"):
    i = idx[cell]
    row = {}
    for key in dir(c.c):
        if key.startswith(("g_ion", "e_ion", "pow_", "slope_", "k_", "e_a", "e_b", "e_c", "tau_max", "g_m", "c_m", "e_"[:2] + "r", "e_leak", "e_syn")) or key in ("c_m", "g_m"):
            a = getattr(c.c, key)
            try:
                v = a[0, i] if a.ndim == 2 else a[i]
                row[key] = round(float(v), 5)
            except Exception:
                pass
    print(cell, row)
print("all struct fields:", [k for k in dir(c.c) if not k.startswith("_")][:120])
ports = {k: (len(v) if hasattr(v, "__len__") else v) for k, v in n.ports.items()}
print("ports:", ports)
drv = n.ports["DRIVE"]
drv = np.atleast_1d(drv)
print("DRIVE targets:", [names[int(x)] for x in drv][:60])
print("HUNT_INIT_E_r targets:", [names[int(x)] for x in np.atleast_1d(n.ports["HUNT_INIT_E_r"])][:20])
# inputs into the biarticular rectus layer and its outputs
for cell in ("PF_BI_JOINT_RECT_r", "PF_BI_JOINT_HAM_r", "MN_vas_int_r", "MN_rect_fem_r", "MN_bifemsh_r", "MN_iliacus_r"):
    i = idx[cell]
    into = sorted([(names[c.pre[e]], round(float(c.gmax[e]), 4)) for e in np.flatnonzero(c.post == i)], key=lambda x: -x[1])
    outof = sorted([(names[c.post[e]], round(float(c.gmax[e]), 4)) for e in np.flatnonzero(c.pre == i)], key=lambda x: -x[1])
    print(cell, "\n   in :", into, "\n   out:", outof)
