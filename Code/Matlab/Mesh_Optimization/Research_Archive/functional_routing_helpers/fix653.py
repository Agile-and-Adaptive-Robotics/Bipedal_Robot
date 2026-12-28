p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/fr_cases27.m'
lines = open(p, encoding='utf-8').read().split('\n')
# locate the corrupt fprintf: the line whose strip starts with "fprintf('FR_CASES27: add_mag3 femur seed home"
idx = None
for i, l in enumerate(lines):
    if l.strip().startswith("fprintf('FR_CASES27: add_mag3 femur seed home"):
        idx = i
        break
assert idx is not None, 'anchor fprintf not found'
# the corrupt statement spans 3 lines: idx (string with embedded newline),
# idx+1 (continuation "', ..."), idx+2 ("zh0 * 1000);")
assert "zh0 * 1000" in lines[idx + 2], 'unexpected block shape: %r' % lines[idx + 2]
repl = [
    "    fprintf('FR_CASES27: add_mag3 femur seed home z_pelvis = %.1f mm', zh0 * 1000);",
    "    fprintf(char(10));",
]
lines[idx:idx + 3] = repl
open(p, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
print('corrupt fprintf at line', idx + 1, 'replaced with 2 clean lines')
