import io, re

base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'

# (file, old, new) exact repairs for the merge-script collateral damage
fixes = [
    # --- fr_cases.m: the lb/ub loop lost its ]];  after the ')' ---
    ('demo/fr_cases.m',
     "    lb(3 * m - 2:3 * m) = [-1; -1; C.standoff_mm(1);\n    ub(3 * m - 2:3 * m) = [1; 1; C.standoff_mm(2);\nend",
     "    lb(3 * m - 2:3 * m) = [-1; -1; C.standoff_mm(1)];\n    ub(3 * m - 2:3 * m) = [1; 1; C.standoff_mm(2)];\nend"),
    # --- fr_objective.m: softOverlap perp line lost its ] ---
    ('obj/fr_objective.m',
     "        perp = [perp, cross(u, perp(:, 1));",
     "        perp = [perp, cross(u, perp(:, 1))];"),
    # --- fr_layeringProof.m L91: check closing (was ');]' -> ');') ---
    # (handled generically below for fprintf([' ... ], args); lines that lost ])
]

for f, old, new in fixes:
    p = base + f
    src = io.open(p, encoding='utf-8').read()
    assert old in src, (f, old[:60])
    src = src.replace(old, new)
    io.open(p, 'w', encoding='utf-8', newline='\n').write(src)
    print('fixed', f)

# generic repair: for every merged fprintf([... ...], args); line, the
# closing ] of the format bracket was eaten by the ');]'->');' pass when it
# sat immediately before end-of-line. Re-add ] where a line that OPENS
# fprintf([ closes with args + ); and the [ group never closed.
# We detect: line contains "fprintf([" and the balance of [ ] on the line
# (ignoring %-escapes in strings naively) leaves the format bracket open at
# the final ");"  -> insert ] before the final ");
for f in ['fr_sensitivity_gate.m', 'fr_layeringProof.m', 'fr_wrappingCheck.m',
          'demo/fr_cases.m', 'fr_diameterCheck.m', 'fr_identities.m',
          'mech/fr_spans.m', 'pack/fr_obstacles.m']:
    p = base + f
    lines = io.open(p, encoding='utf-8').read().split('\n')
    out = []
    nfix = 0
    for ln in lines:
        if re.search(r"fprintf\(\[|=\s*\[|sprintf\(\[", ln) and ln.rstrip().endswith(');'):
            # count brackets ignoring quoted strings
            code = re.sub(r"'(?:[^']|'')*'", "''", ln)
            if code.count('[') > code.count(']'):
                ln = ln.rstrip()[:-2] + ']);'
                nfix += 1
        out.append(ln)
    if nfix:
        io.open(p, 'w', encoding='utf-8', newline='\n').write('\n'.join(out))
        print(f, 're-]', nfix)
print('done')
