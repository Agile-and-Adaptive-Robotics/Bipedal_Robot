import io, re

base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'

# 1. stray ", ]" at line end where args continue on the next line: drop the ]
for f in ['fr_layeringProof.m', 'fr_sensitivity_gate.m', 'fr_wrappingCheck.m']:
    p = base + f
    src = io.open(p, encoding='utf-8').read()
    n = len(re.findall(r', \]\n', src))
    src = re.sub(r', \]\n', ',\n', src)
    # also handle the identical case at end-of-file or before \r
    src = re.sub(r', \]\r\n', ',\r\n', src)
    io.open(p, 'w', encoding='utf-8', newline='\n').write(src)
    print(f, 'stray ] fixed', n)

# 2. fr_setup.m: restore the line-end ... before the trailing comments that
#    the midline-dot pass ate
p = base + 'fr_setup.m'
src = io.open(p, encoding='utf-8').read()
fixes = [
    ("C.Xi = struct('Xi0_flx', 0.00393737, % m  (flexor pick 77)",
     "C.Xi = struct('Xi0_flx', 0.00393737, ...     % m  (flexor pick 77)"),
    ("    'Xi1', 39978.7, % N/m (shared pair)",
     "    'Xi1', 39978.7, ...                      % N/m (shared pair)"),
    ("    'Xi2', 14733.8, % N/m (shared pair)",
     "    'Xi2', 14733.8, ...                      % N/m (shared pair)"),
    ("    'Xi3', 0.158289, % dimensionless wrapping loss",
     "    'Xi3', 0.158289, ...                     % dimensionless wrapping loss"),
    ("    'Xi0_ext', -0.00637802, % m  (extensor pick 32)",
     "    'Xi0_ext', -0.00637802, ...              % m  (extensor pick 32)"),
]
for old, new in fixes:
    if old in src:
        src = src.replace(old, new)
        print('setup line restored:', old[:50])
    else:
        print('SETUP MISS:', old[:50])
io.open(p, 'w', encoding='utf-8', newline='\n').write(src)
print('done')
