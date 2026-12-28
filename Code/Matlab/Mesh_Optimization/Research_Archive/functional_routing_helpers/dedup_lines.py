import io

base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'

# line-based dedup (no backslash matching)
jobs = {
    'fr_layeringProof.m': ('violates<0', 'ok = ok && d2ok;', 'ok = ok && d2ok;'),
    'fr_sensitivity_gate.m': ('|df| %.2e', 'end', 'end'),
}
for f, (marker, keep, newline) in jobs.items():
    p = base + f
    lines = io.open(p, encoding='utf-8').read().split('\n')
    hit = [i for i, ln in enumerate(lines)
           if marker in ln and keep in ln and ln.strip().startswith("'")]
    print(f, 'orphan lines found:', hit)
    for i in sorted(hit, reverse=True):
        lines[i] = newline
    io.open(p, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
print('done')
