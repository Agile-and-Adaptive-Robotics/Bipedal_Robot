import io, re

base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'
files = ['fr_sensitivity_gate.m', 'fr_layeringProof.m', 'fr_wrappingCheck.m',
         'demo/fr_cases.m', 'fr_diameterCheck.m', 'fr_setup.m',
         'fr_identities.m', 'pack/fr_obstacles.m', 'obj/fr_objective.m',
         'mech/fr_spans.m']
for f in files:
    p = base + f
    src = io.open(p, encoding='utf-8').read()
    n = src.count(');]')
    src = src.replace(');]', ');')
    io.open(p, 'w', encoding='utf-8', newline='\n').write(src)
    print(f, 'fixed', n)
