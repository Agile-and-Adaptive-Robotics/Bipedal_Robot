
addpath('D:/GitHub/Bipedal_Robot/tmp/functional_routing_20261103/packaging_v2_build');
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup(); kin = fr_kinematics(C.osimStock);
CASES = fr_cases27(C, kin);
idx = find(strcmp({CASES.group}, 'vas_int'), 1);
cs = CASES(idx);
p = struct('L0', cs.L0Seed, 'split', 0.5);
q0 = kin.qDefault;
T10 = cs.passes{1}.T1(kin, q0);
used = find(cs.rowUse{1});
exIdx = used(cs.cross(1) - 1);
if isempty(exIdx)
    exIdx = max(numel(used) - 1, 1);
end
insSeed = cs.seedLoc(used(end), :);
dbSeed = insSeed + [0, p.L0 * (1 - p.split), 0];
dbPatch = fr_patch(C, 'Tibia', 'tibia_r', dbSeed, 15);
dbTib = dbPatch.project(0, 0, 0.005);
qq = cs.passes{1}.qStructs{end};   % knee = 0 pose
T1 = cs.passes{1}.T1(kin, qq);
e1 = cs.seedLoc(exIdx, :)
e2 = (T1(1:3, 1:3) * dbTib' + T1(1:3, 4))'
d = norm(e2 - e1)
u = (e2 - e1) / d
perp = cross(u, [0; 0; 1]);
perp = perp / norm(perp)
Rmin = 0.075;
if d < 2 * Rmin
    hR = Rmin - sqrt(Rmin^2 - (d / 2)^2);
else
    hR = 0;
end
h = max(0.025, hR)
apex = 0.5 * (e1 + e2) + 1 * h * perp
[Rc, cenc] = fr_circum_local(e1(1:2), apex(1:2), e2(1:2));
fprintf('R from fr_circum-style: %.1f mm
', Rc * 1e3);
function [R, cen] = fr_circum_local(p1, p2, p3)
ax = p1(1); ay = p1(2); bx = p2(1); by = p2(2); cx = p3(1); cy = p3(2);
dd = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
a2 = ax^2 + ay^2; b2 = bx^2 + by^2; c2 = cx^2 + cy^2;
cen = [(a2 * (by - cy) + b2 * (cy - ay) + c2 * (ay - by)); ...
    (a2 * (cx - bx) + b2 * (ax - cx) + c2 * (bx - ax))] / dd;
R = norm(p1 - cen);
end
