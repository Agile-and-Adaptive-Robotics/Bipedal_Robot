import os
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/fr_cases27.m'
lines = open(p, encoding='utf-8').read().split('\n')
out = 'D:/GitHub/Bipedal_Robot/tmp/functional_routing_20261103'
Ks = [560, 580, 600, 610, 615, 620, 625, 630, 635, 640, 650, 660, 676]
for K in Ks:
    body = lines[:K] + ['end'] * 30
    body[0] = body[0].replace('function CASES = fr_cases27(C, kin, overrides, opts)', 'function bisectK(C, kin, overrides, opts)')
    open(os.path.join(out, 'bisectK%d.m' % K), 'w', encoding='ascii').write('\n'.join(body))
print('variants:', Ks)
