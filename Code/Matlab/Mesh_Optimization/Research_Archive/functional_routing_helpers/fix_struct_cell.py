import io
base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'

# fr_cases: fr_newPass field-by-field (cell trap) + movable empty struct array fix
p = base + 'demo/fr_cases.m'
s = io.open(p, encoding='utf-8').read()
old = """function pass = fr_newPass(name, coord1, coord2, th1, th2, T1fn, T2fn)
pass = struct('name', name, 'sweptCoord', coord1, 'sweptCoord2', coord2, ...
    'th1', reshape(th1, 1, []), 'th2', reshape(th2, 1, []), ...
    'T1', T1fn, 'T2', T2fn, 'qStructs', {});
end"""
assert old in s
new = """function pass = fr_newPass(name, coord1, coord2, th1, th2, T1fn, T2fn)
% NB: build field by field - struct('qStructs', {}) would create a 0x0
% struct array (the struct-with-cell-value trap)
pass = struct();
pass.name = name;
pass.sweptCoord = coord1;
pass.sweptCoord2 = coord2;
pass.th1 = reshape(th1, 1, []);
pass.th2 = reshape(th2, 1, []);
pass.T1 = T1fn;
pass.T2 = T2fn;
pass.qStructs = {};
end"""
s = s.replace(old, new)
# movable: struct(..., {}, ...) is a 0x0 struct array (works with dynamic
# indexing cs.movable(1) = ... but numel([cs.movable.row]) breaks on it);
# keep it but ensure fr_finishCase handles empty - simplest: replace with
# the same field-by-field init and an emptiness guard where indexed.
old2 = "cs.movable = struct('row', {}, 'cloud', {}, 'radius_mm', {}, 'patch', {});"
assert old2 in s
s = s.replace(old2, "cs.movable = struct('row', {}, 'cloud', {}, 'radius_mm', {}, 'patch', {});  % 0x0 struct array placeholder; replaced by fr_movable on first add")
io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('fr_cases ok')

# fr_evalRoute transitions init: struct({}, ...) -> same trap; make it empty
# struct with fields via a guard instead
p = base + 'routes/fr_evalRoute.m'
s = io.open(p, encoding='utf-8').read()
old = """out.transitions = struct('name', {}, 'coord', '', 'range', [0 0], ...
    'active', false, 'coordValue', 0);"""
assert old in s
new = """out.transitions = repmat(struct('name', '', 'coord', '', 'range', ...
    [0 0], 'active', false, 'coordValue', 0), 0, 1);"""
s = s.replace(old, new)
io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('fr_evalRoute ok')

# fr_newCase movable init (same line) already covered; check other files
p = base + 'pack/fr_layers.m'
s = io.open(p, encoding='utf-8').read()
old = "sched = struct('ids', {order}, 'region', {repmat({''}, 1, numel(order))});"
if old in s:
    new = """sched = struct();
sched.ids = order;
sched.region = repmat({''}, 1, numel(order));"""
    s = s.replace(old, new)
    io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
    print('fr_layers ok')
