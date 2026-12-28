import io

base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'

# (file, line-of-first, 1-based): join line N with line N+1 (these are the
# dangling-comma sites the scan flagged)
jobs = [
    ('fr_sensitivity_gate.m', 115),
    ('fr_sensitivity_gate.m', 160),
    ('fr_sensitivity_gate.m', 190),
    ('fr_wrappingCheck.m', 37),
    ('fr_identities.m', 42),
    ('fr_layeringProof.m', 110),
    ('fr_layeringProof.m', 122),
]

# process bottom-up per file so line numbers stay valid
from collections import defaultdict
byfile = defaultdict(list)
for f, n in jobs:
    byfile[f].append(n)

for f, nums in byfile.items():
    p = base + f
    lines = io.open(p, encoding='utf-8').read().split('\n')
    for n in sorted(nums, reverse=True):
        a = lines[n - 1]
        b = lines[n]
        lines[n - 1] = a.rstrip() + ' ' + b.strip()
        del lines[n]
        print(f, 'joined', n)
    io.open(p, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
print('done')
