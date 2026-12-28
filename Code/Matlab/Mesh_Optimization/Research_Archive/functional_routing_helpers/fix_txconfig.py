import io, re
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/demo/fr_cases.m'
s = io.open(p, encoding='utf-8').read()

# 1. replace every struct(...) txConfig construction with the helper call
pat = re.compile(
    r"cs\.txConfig = struct\('nPulleyBPA', \[([^\]]+)\], \.\.\.\n"
    r"    'tackleLineParts', \[([^\]]+)\], 'gain', \[([^\]]+)\], \.\.\.\n"
    r"    'routingMode', \{'([^']+)', '([^']+)'\}, \.\.\.\n"
    r"    'tackleFamily', '([^']+)'\);")

def repl(m):
    return ("cs.txConfig = fr_txConfig([%s], [%s], [%s], '%s', '%s', '%s');"
            % (m.group(1), m.group(2), m.group(3), m.group(4), m.group(5),
               m.group(6)))

s2, nsub = pat.subn(repl, s)
print('txConfig replacements:', nsub)
assert nsub == 5, nsub

# 2. add the helper function before fr_movable
helper = """
function cfg = fr_txConfig(nPulleyBPA, tackleLineParts, gain, rm1, rm2, ...
    tackleFamily)
% field-by-field (a struct(...) call with the routingMode CELL value would
% broadcast txConfig into a 1x2 struct array - the struct-with-cell trap)
cfg = struct();
cfg.nPulleyBPA = nPulleyBPA;
cfg.tackleLineParts = tackleLineParts;
cfg.gain = gain;
cfg.routingMode = {rm1, rm2};
cfg.tackleFamily = tackleFamily;
end

function mv = fr_movable(row, cloud, radius_mm)"""
old_mv = "function mv = fr_movable(row, cloud, radius_mm)"
assert old_mv in s
s2 = s2.replace(old_mv, helper, 1)
io.open(p, 'w', encoding='utf-8', newline='\n').write(s2)
print('fr_cases ok')
