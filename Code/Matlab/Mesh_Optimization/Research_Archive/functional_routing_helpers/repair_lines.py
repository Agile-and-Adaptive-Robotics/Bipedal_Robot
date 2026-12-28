import io, re, glob

# Repair rule: in each botched line the damage is
#   ...<text1>[  ... 'text2' ... ');]<maybe args>]
# i.e. a stray '[' before the '  ...' and a stray ']' at the very end.
# Correct form: bracket the WHOLE string-pieces group:
#   fprintf(['text1' ... 'text2\n'], args);
base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'
files = ['fr_sensitivity_gate.m', 'fr_layeringProof.m', 'fr_wrappingCheck.m',
         'demo/fr_cases.m', 'fr_diameterCheck.m', 'fr_setup.m',
         'fr_identities.m', 'pack/fr_obstacles.m', 'obj/fr_objective.m',
         'mech/fr_spans.m']
for f in files:
    p = base + f
    src = io.open(p, encoding='utf-8').read()
    # 1. drop the stray ']' immediately after ');' (line end)
    src = re.sub(r'\)\];', ');', src)
    # 2. drop the stray '[' that directly precedes '  ... ' inside a line
    #    (the merge inserted "[<stuff>['  ... " forms; normalize any
    #     "['  ... " back to "'  ... " — no wait: we need brackets AROUND
    #     the strings. Here we simply remove BOTH stray brackets, because
    #     the surviving '  ... ' continuations at STATEMENT level are then
    #     repaired in pass 2 below.
    src = src.replace("['  ... ", "' ... ")
    src = src.replace("[' ... ", "' ... ")
    io.open(p, 'w', encoding='utf-8', newline='\n').write(src)
print('pass 1 done')
