import io, re, glob

base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'
files = ['fr_sensitivity_gate.m', 'fr_layeringProof.m', 'fr_wrappingCheck.m',
         'demo/fr_cases.m', 'fr_diameterCheck.m', 'fr_setup.m',
         'fr_identities.m', 'pack/fr_obstacles.m', 'obj/fr_objective.m',
         'mech/fr_spans.m', 'demo/fr_solveCase.m', 'pack/fr_runLayered.m',
         'obj/../mech/fr_mechBuild.m']

for f in files:
    p = base + f
    src = io.open(p, encoding='utf-8').read()
    lines = src.split('\n')
    out = []
    n = 0
    for ln in lines:
        # strip trailing comment? keep simple: only handle mid-line dots
        if ' ... ' in ln.rstrip() and not ln.rstrip().endswith('...'):
            # a line with dots in the middle AND other content after them
            # is invalid; merge the pieces: ' ... ' between strings -> space,
            # ', ... ' between args -> ', '
            new = re.sub(r"'\s*\.\.\.\s*'", "' '", ln)        # string joins
            new = re.sub(r",\s*\.\.\.\s*", ", ", new)          # arg joins
            if new != ln:
                ln = new
                n += 1
        out.append(ln)
    if n:
        io.open(p, 'w', encoding='utf-8', newline='\n').write('\n'.join(out))
        print(f, 'fixed lines', n)
print('done')
