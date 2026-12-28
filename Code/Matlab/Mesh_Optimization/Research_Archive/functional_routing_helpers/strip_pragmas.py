import io, re, glob, os

base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/'
targets = glob.glob(base + 'campaign_20261103/**/*.m', recursive=True)
targets.append(base + 'sensitivity_gate.m')
tot = 0
for p in targets:
    s = io.open(p, encoding='utf-8').read()
    s2, n = re.subn(r'\s*%#ok<[^>]*>', '', s)
    if n:
        io.open(p, 'w', encoding='utf-8', newline='\n').write(s2)
        tot += n
        print(os.path.relpath(p, base), 'pragmas stripped:', n)
print('total', tot)
