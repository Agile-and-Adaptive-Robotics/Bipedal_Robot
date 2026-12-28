p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/fr_cases27.m'
s = open(p, encoding='utf-8').read()
lines = s.split('\n')
# the inserted block: from '% centerline-safe seed' through the fprintf close
start = next(i for i, l in enumerate(lines) if l.startswith('% centerline-safe seed'))
end = next(i for i, l in enumerate(lines) if i > start and 'norm(bestP - p0)' in l)
print('block lines', start + 1, '..', end + 1)
# variant A: block removed
a = lines[:start] + lines[end + 1:]
open('D:/GitHub/Bipedal_Robot/tmp/functional_routing_20261103/tA.m', 'w', encoding='ascii').write('\n'.join(a).replace('function CASES = fr_cases27(C, kin, overrides, opts)', 'function tA(C, kin, overrides, opts)'))
# variant B: block present, fprintf replaced with a no-arg print
b = list(lines)
b[end - 2] = "        fprintf('FR_CASES27: add_mag3 femur seed recentered for z>=0.');"
open('D:/GitHub/Bipedal_Robot/tmp/functional_routing_20261103/tB.m', 'w', encoding='ascii').write('\n'.join(b).replace('function CASES = fr_cases27(C, kin, overrides, opts)', 'function tB(C, kin, overrides, opts)'))
print('variants written')
