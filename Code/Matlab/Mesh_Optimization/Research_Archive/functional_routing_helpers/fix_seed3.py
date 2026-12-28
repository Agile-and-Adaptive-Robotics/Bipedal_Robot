import io
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/demo/fr_cases.m'
s = io.open(p, encoding='utf-8').read()

old = """mLgrid = fr_mLGrid(cs, kin);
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

new = """mLgrid = fr_mLGrid(cs, kin);
mLmax = max(mLgrid);
dML = mLmax - min(mLgrid);
kmaxF = fr_kmaxFraction(C, cs.diaStr);
G = max(max(cs.txConfig.gain), 1);
% case-scaled fitting stand-in (the 25 mm probe fixture fits a ~0.7 m
% route; master item 2's fittings of record come from CAD later)
cs.fittingLength = min(C.fittingLength, max(0.008, 0.07 * mLmax));
% SEEDS DERIVED FROM THE CLASS'S OWN CLOSURE (BiPam_pulley2_20261022
% fortzBi2): with the theta0 (longest-route) cell taken as the taut
% reference, s(theta) = [rest - mL(theta) + tendon + 2*fit] -
% dML*(1 - 1/G) at the shortest-route cell, so feasibility
% (0 <= s <= KMAX*rest) pins
%   tendon <= mLmax - dML*(1 - 1/G)/(0.95*KMAX) - 2*fit - safety
%   rest   = mLmax - tendon - 2*fit
% (s = 0 at theta0 = boundary-taut, not slack; the class clamps sLo = 0).
% Initial estimates of record; the solver + the class's own feasibility
% flags refine them.
cs.tendonSeed = mLmax - dML * (1 - 1 / G) / (0.95 * kmaxF) - ...
    2 * cs.fittingLength - 0.003;
tendonFloor = 2 * cs.fittingLength + 0.004;
if cs.tendonSeed < tendonFloor
    cs.tendonSeed = tendonFloor;
end
cs.L0Seed = max(0.03, mLmax - cs.tendonSeed - 2 * cs.fittingLength);
cs.tendonHardware_m = cs.seedSpan.requiredSpan_m;"""
assert old in s, 'seed block'
s = s.replace(old, new)
io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('fr_cases ok')

# fr_mechBuild: use the case's fitting length
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/mech/fr_mechBuild.m'
s = io.open(p, encoding='utf-8').read()
old = """        m = BiPam_pulley2_20261022(caseDef.name, loc, caseDef.cross, ...
            caseDef.diaNum, Ti, rest, kmax, design.tendon, ...
            C.fittingLength, C.pressure, xi0Eff_i, xi1, xi2, wraps, ...
            mergeCfg(cfg, cfgMount));"""
new = """        fitn = caseFitting(C, caseDef);
        m = BiPam_pulley2_20261022(caseDef.name, loc, caseDef.cross, ...
            caseDef.diaNum, Ti, rest, kmax, design.tendon, ...
            fitn, C.pressure, xi0Eff_i, xi1, xi2, wraps, ...
            mergeCfg(cfg, cfgMount));"""
assert old in s, 'mech build call'
s = s.replace(old, new)
helper = """
function f = caseFitting(C, caseDef)
if isfield(caseDef, 'fittingLength') && ~isempty(caseDef.fittingLength)
    f = caseDef.fittingLength;
else
    f = C.fittingLength;
end
end
"""
s = s.rstrip() + '\n' + helper
io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('fr_mechBuild ok')
