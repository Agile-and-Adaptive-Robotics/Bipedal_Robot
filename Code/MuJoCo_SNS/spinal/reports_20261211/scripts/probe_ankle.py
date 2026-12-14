import sys
sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
from compile_network import *  # noqa: F401,F403,E402
import numpy as np
n, m, d = build(contra_fraction=.5, stage=1, hip_input=0.)
print("names ordered like indices:", all(n.names[i] == x for i, x in enumerate(list(n.names))), len(n.names), len(n.idx), n.idx["MN_vas_int_r"], list(n.names).index("MN_vas_int_r"))
c = n.compiled
names = list(n.names)
for cell in ("PF_KNEE-E_r", "PF_KNEE-F_r", "MN_soleus_r", "MN_tib_ant_r", "MN_glut_max1_r", "MN_semimem_r", "MN_sar_r", "PF_FUNC_ANKLE_Z_P_r"):
    i = n.idx[cell]
    into = sorted([(names[c.pre[e]], round(float(c.gmax[e]), 4), float(c.reversal[e])) for e in np.flatnonzero(c.post == i) if c.gmax[e] > 0], key=lambda x: -abs(x[1]))
    outof = sorted([(names[c.post[e]], round(float(c.gmax[e]), 4), float(c.reversal[e])) for e in np.flatnonzero(c.pre == i) if c.gmax[e] > 0], key=lambda x: -abs(x[1]))
    print(cell, "\n   in :", into, "\n   out:", outof)
print("e_lo, e_hi range:", float(np.min(c.e_lo[c.g_max_non > 0])) if hasattr(c, "g_max_non") else "-", float(c.e_hi.max()), float(c.e_lo.min()))
print("reversals used:", sorted(set(np.round(c.reversal[c.gmax > 0], 1))))
