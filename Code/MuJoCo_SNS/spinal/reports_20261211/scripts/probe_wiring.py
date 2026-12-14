"""Print the wiring of the leg pattern cells in the combined network (read-only probe)."""
import sys, json, collections
sys.path.insert(0, r'D:/temp/biw2l_lumbar_campaign_dec10/neural')
import compile_network as CN
n, m, d = CN.build(contra_fraction=.5, stage=2, hip_input=0.)
c = n.compiled
names = n.names
print('cells', len(names))
fam = collections.Counter(x.split('_')[0] for x in names)
print('families', dict(fam))
pf = [x for x in names if x.startswith(('PF_', 'RG_', 'In'))]
print('PF/RG/IN names (%d):' % len(pf)); print(' '.join(pf))
def pre_of(t, gmin=.03):
    ix = np.flatnonzero((c.post == n.idx[t]) & (c.gmax >= gmin))
    return [(names[c.pre[i]], round(float(c.gmax[i]), 3), round(float(c.reversal[i]), 1)) for i in ix]
import numpy as np
out = {}
for t in ['MN_vas_int_r', 'MN_vas_lat_r', 'MN_rect_fem_r', 'MN_iliacus_r', 'MN_glut_max1_r', 'MN_glut_med1_r', 'MN_semimem_r', 'MN_bifemsh_r', 'MN_gastroc_r', 'MN_soleus_r', 'MN_tib_ant_r', 'MN_ercspn_r', 'MN_ercspn_l', 'MN_extobl_l']:
    if t in n.idx:
        out[t] = pre_of(t)
for t in ['PF_KNEE-E_r', 'PF_KNEE-F_r', 'PF_HIP-F_r', 'PF_HIP-E_r', 'PF_FUNC_HIP_X_P_r', 'PF_FUNC_HIP_X_N_r', 'PF_AN KLE-E_r'.replace(' ', ''), 'RG_E_r', 'RG_F_r']:
    if t in n.idx:
        out[t] = pre_of(t)
json.dump(out, open(r'D:/temp/queue_20261211/out/wiring_probe.json', 'w'), indent=0)
for t, v in out.items():
    print('\n==', t)
    groups = collections.defaultdict(list)
    for s, g, r in v:
        groups[s.rsplit('_', 1)[0] if s[-2:] in ('_r', '_l') else s].append((s, g, r))
    for k, v2 in groups.items():
        print('  %-28s %s' % (k, ' '.join('%s:%s' % (s[-2:], g) for s, g, r in v2) if len(v2) > 1 else '%s:%s' % (v2[0][0], v2[0][1])))
ports = list(n.inputs)
print('\nports', len(ports))
print('FUNC ports:', [p for p in ports if p.startswith('FUNC')])
print('other non-standard ports:', [p for p in ports if not p.startswith(('Ia_', 'II_', 'Ib_', 'POST_', 'FUNC_', 'IaIN_', 'MN_'))][:60])
print('goal keys:', list(n.goal.keys()) if hasattr(n, 'goal') and isinstance(n.goal, dict) else type(n.goal))
print('geometry edges', len(n.geom_edges), 'ff_gain', getattr(n, 'ff_gain', None) if not hasattr(getattr(n, 'ff_gain', None), 'shape') else n.ff_gain.shape)
