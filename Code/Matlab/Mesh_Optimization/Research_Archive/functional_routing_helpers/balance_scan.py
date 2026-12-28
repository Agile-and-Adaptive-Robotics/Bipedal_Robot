import io, glob, re

base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'
files = ['fr_sensitivity_gate.m', 'fr_layeringProof.m', 'fr_wrappingCheck.m',
         'demo/fr_cases.m', 'fr_diameterCheck.m', 'fr_setup.m',
         'fr_identities.m', 'pack/fr_obstacles.m', 'obj/fr_objective.m',
         'mech/fr_spans.m']

def strip_line(ln):
    # remove comments (naive: % not inside quotes) and string contents
    out = []
    inq = False
    i = 0
    while i < len(ln):
        c = ln[i]
        if inq:
            if c == "'":
                if i + 1 < len(ln) and ln[i+1] == "'":
                    i += 2
                    continue
                inq = False
            i += 1
            continue
        if c == '%':
            break
        if c == "'":
            inq = True
            i += 1
            continue
        out.append(c)
        i += 1
    return ''.join(out)

for f in files:
    p = base + f
    lines = io.open(p, encoding='utf-8').read().split('\n')
    depth = 0
    problems = []
    for i, ln in enumerate(lines):
        code = strip_line(ln)
        for c in code:
            if c == '[':
                depth += 1
            elif c == ']':
                depth -= 1
                if depth < 0:
                    problems.append((i + 1, 'negative depth', ln.strip()[:80]))
                    depth = 0
        t = code.strip()
        if t.endswith(';') and depth > 0 and '...' not in code and not t.endswith(','):
            problems.append((i + 1, 'semicolon at depth %d' % depth, ln.strip()[:80]))
    if problems:
        print('===', f)
        for pr in problems[:8]:
            print('  L%d %s | %s' % pr)
