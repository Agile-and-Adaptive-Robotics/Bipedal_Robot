import io
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/demo/fr_cases.m'
s = io.open(p, encoding='utf-8').read()

# 1. hip cases: tackle G=2 (the route length variation over the hip ROM
# exceeds a single BPA's contraction band; the tackle divides the travel
# demand), family L (bundle-line reaction loads exceed M's 667 N)
old = """cs.hasTackle = false;
cs.txConfig = struct('nPulleyBPA', [nBPA, 1], ...
    'tackleLineParts', [1, 1], 'gain', [1, 1], ...
    'routingMode', {'moving_via', 'moving_via'}, ...
    'tackleFamily', 'none');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];
cs.passes{1} = fr_newPass('hip_sweep', coord1, coord2, th1, th2, ...
    @(k, q) fr_hipT(q, hipPivot), @(k, q) eye(4));"""
new = """cs.hasTackle = true;
% G=2 tackle at the hip crossing: the route-length variation over the hip
% ROM exceeds a single BPA's contraction band, so the tackle divides the
% travel demand (PULLEY_SWEEP_DIRECTIVE_20261021 scheme). Family L: the
% bundle-line reaction (~kN) exceeds the M family's 667 N catalog capacity.
cs.txConfig = fr_txConfig([nBPA, 1], [1, 2], [1, 2], 'moving_via', ...
    'moving_via', 'L');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];
cs.passes{1} = fr_newPass('hip_sweep', coord1, coord2, th1, th2, ...
    @(k, q) fr_hipT(q, hipPivot), @(k, q) eye(4));"""
assert old in s
s = s.replace(old, new)

# 2. ercspn: tackle G=2 family L (3x20 mm bundle; the rated-load hard
# constraint is expected to FLAG the handoff's documented overload case:
# 3x20mm at G=2 puts ~2x bundle force on the shared line - kept visible,
# not silently resized)
old = """cs.hasTackle = false;
cs.txConfig = struct('nPulleyBPA', [3, 1], ...
    'tackleLineParts', [1, 1], 'gain', [1, 1], ...
    'routingMode', {'moving_via', 'moving_via'}, ...
    'tackleFamily', 'none');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];   % lumbar extension axis z (osim back joint)"""
new = """cs.hasTackle = true;
% G=2 tackle (lumbar ROM length variation); family L. NOTE: the 3x20 mm
% bundle reaction at G=2 (~2x3x Fmax/2 on the shared line) EXCEEDS the L
% family's 3003 N catalog capacity at full bundle force - the rated-load
% hard constraint flags exactly the handoff's documented overload case;
% the discrete redesign (load-separated branches) is a later campaign item.
cs.txConfig = fr_txConfig([3, 1], [1, 2], [1, 2], 'moving_via', ...
    'moving_via', 'L');
cs.primaryCrossing = 1;
cs.primaryAxis = [0; 0; 1];   % lumbar extension axis z (osim back joint)"""
assert old in s
s = s.replace(old, new)

# 3. seed formula: length-range-driven with the tackle gain
old = """mLgrid = fr_mLGrid(cs, kin);
dML = max(mLgrid) - min(mLgrid);
kmaxF = fr_kmaxFraction(C, cs.diaStr);
cLo = 0.1 * kmaxF;
cs.L0Seed = max(0.03, dML / max(0.8 * kmaxF, 0.02));
cs.tendonSeed = max(mLgrid) - cs.L0Seed * (1 - cLo);
cs.tendonHardware_m = cs.seedSpan.requiredSpan_m;"""
new = """mLgrid = fr_mLGrid(cs, kin);
dML = max(mLgrid) - min(mLgrid);
kmaxF = fr_kmaxFraction(C, cs.diaStr);
G = max(max(cs.txConfig.gain), 1);
% seeds of record (initial estimates; the solver + the class's own
% feasibility flags refine them):
%   rest  >= dML / (0.8*KMAX*G)   (the tackle divides the travel demand)
%   tendon: mLmax - rest*(1 - 0.1*KMAX), floored at two fittings + slack,
%   then rest re-derived as (mLmax - tendon)/(1 - 0.9*KMAX/G)
cs.L0Seed = max(0.03, dML / max(0.8 * kmaxF * G, 0.02));
cs.tendonSeed = max(mLgrid) - cs.L0Seed * (1 - 0.1 * kmaxF);
tendonFloor = 2 * C.fittingLength + 0.01;
if cs.tendonSeed < tendonFloor
    cs.tendonSeed = tendonFloor;
    cs.L0Seed = (max(mLgrid) - cs.tendonSeed) / ...
        max(1 - 0.9 * kmaxF / G, 0.3);
end
cs.tendonHardware_m = cs.seedSpan.requiredSpan_m;"""
assert old in s
s = s.replace(old, new)
io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('ok')
