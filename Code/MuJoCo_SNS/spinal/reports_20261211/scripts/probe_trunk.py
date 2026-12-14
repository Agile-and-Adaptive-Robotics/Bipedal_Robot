import sys
sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
from compile_network import *  # noqa: F401,F403,E402
import numpy as np
n, m, d = build(contra_fraction=.5, stage=1, hip_input=0.)
c = n.compiled
names = list(n.names)
for cell in ("MN_ercspn_r", "MN_intobl_r", "MN_extobl_l", "PF_FUNC_LUM_X_N_mid", "PF_FUNC_LUM_Y_P_mid"):
    i = n.idx[cell]
    into = sorted([(names[c.pre[e]], round(float(c.gmax[e]), 4), float(c.reversal[e])) for e in np.flatnonzero(c.post == i) if c.gmax[e] > 0], key=lambda x: -abs(x[1]))
    print(cell, "in:", into)
leg = [x for x in names if x.startswith(("PF_HIP-", "PF_KNEE-", "PF_IN_HIP-", "PF_IN_KNEE-", "PF_BI_JOINT_"))]
trunk = [n.idx[x] for x in names if x.startswith(("MN_ercspn", "MN_intobl", "MN_extobl", "PF_FUNC_LUM"))]
cross = [(names[c.pre[e]], names[c.post[e]], round(float(c.gmax[e]), 4)) for e in np.flatnonzero(np.isin(c.pre, [n.idx[x] for x in leg]) & np.isin(c.post, trunk))]
print("leg pattern cells -> trunk cells:", len(cross), cross[:20])
