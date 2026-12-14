"""Print the membrane parameters of rhythm, pattern and interneuron cells and their coupling (read only)."""
import sys
sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
import compile_network as CN
import numpy as np
n, m, d = CN.build(contra_fraction=.5, stage=2, hip_input=0.)
c = n.compiled
print('backend', type(c).__name__)
attrs = {k: getattr(c.c, k) for k in dir(c.c) if not k.startswith('_') and isinstance(getattr(c.c, k), np.ndarray) and getattr(c.c, k).ndim == 1 and len(getattr(c.c, k)) == len(n.names)}
print('per-cell arrays:', {k: v.shape[0] for k, v in attrs.items()})
for name in ['RG_E_r', 'RG_F_r', 'PF_KNEE-E_r', 'PF_KNEE-F_r', 'PF_HIP-F_r', 'PF_IN_KNEE-F_r', 'PF_IN_KNEE-E_r', 'PF_FUNC_HIP_X_P_r', 'MN_vas_int_r', 'HUNT_BANK_F_5_r']:
    i = n.idx[name]
    print(name, {k: round(float(v[i]), 4) for k, v in attrs.items()})
for pre, post in [('RG_E_r', 'PF_KNEE-E_r'), ('PF_KNEE-E_r', 'PF_IN_KNEE-F_r'), ('PF_IN_KNEE-F_r', 'PF_KNEE-E_r'), ('PF_KNEE-F_r', 'PF_IN_KNEE-E_r'), ('PF_IN_KNEE-E_r', 'PF_KNEE-F_r'), ('RG_F_r', 'InE_r'), ('InE_r', 'RG_E_r'), ('InF_r', 'RG_F_r'), ('RG_F_r', 'InF_r'), ('RG_E_r', 'InF_r')]:
    e = np.flatnonzero((c.pre == n.idx[pre]) & (c.post == n.idx[post]))
    print(pre, '->', post, 'edges', [(round(float(c.gmax[i]), 4), round(float(c.reversal[i]), 1), round(float(c.elo[i]), 1), round(float(c.erange[i]), 1)) for i in e])
print('edges into PF_IN_KNEE-F_r:', [(n.names[c.pre[i]], round(float(c.gmax[i]), 3)) for i in np.flatnonzero(c.post == n.idx['PF_IN_KNEE-F_r'])])
print('edges out of PF_IN_KNEE-F_r:', [(n.names[c.post[i]], round(float(c.gmax[i]), 3), round(float(c.reversal[i]), 1)) for i in np.flatnonzero(c.pre == n.idx['PF_IN_KNEE-F_r'])])
print('edges into PF_KNEE-F_r:', [(n.names[c.pre[i]], round(float(c.gmax[i]), 3)) for i in np.flatnonzero(c.post == n.idx['PF_KNEE-F_r'])])
print('bank cells:', [x for x in n.names if x.startswith('HUNT_BANK_') and x.endswith('_r')])
