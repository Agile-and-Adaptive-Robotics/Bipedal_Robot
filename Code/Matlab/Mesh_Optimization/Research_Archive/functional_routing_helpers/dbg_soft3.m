addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
setenv('FR_TARGETS_SKIP', '1'); cln = onCleanup(@() setenv('FR_TARGETS_SKIP', ''));
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
csDeep = cases(strcmp({cases.name}, 'hip_flex_ext')); csDeep = csDeep(1);
csSup = cases(strcmp({cases.name}, 'sar_layering')); csSup = csSup(1);
qg = struct('passIdx', 1, 'qList', {csSup.passes{1}.qStructs});
dDeep = fr_unpackX(csDeep, csDeep.xSeed);
env = fr_envelope(C, csDeep, dDeep, kin, csSup.passes{1}.qStructs, 'rigid');
cap = env.capsules{ceil(numel(env.capsules)/2)}(1);
fprintf('cap kind=%s nBPA_deep=%d\n', cap.kind, csDeep.seed.nBPA);
% corridor midpoint -> sar row-2 patch
capMid = 0.5*(cap.p1 + cap.p2);
qRef = csSup.passes{1}.qStructs{ceil(numel(csSup.passes{1}.qStructs)/2)};
candF = {'femur_r', 'pelvis'};
bestDm = inf; selm = 1;
for cb = 1:2
    Tw = fr_bodyT(kin, qRef, candF{cb});
    % no cloud needed: just express midpoint into each frame
    Ti = fr_chainT(kin, qRef, 'ground', candF{cb});
    pm = (Ti(1:3,1:3)*capMid(:) + Ti(1:3,4))';
    fprintf('mid in %s frame: (%.4f, %.4f, %.4f)\n', candF{cb}, pm);
end
% sar seed eval with row-2 patch at midpoint (femur likely owning)
Ti = fr_chainT(kin, qRef, 'ground', 'femur_r');
pmF = (Ti(1:3,1:3)*capMid(:) + Ti(1:3,4))';
csS = csSup;
mv = find([csS.movable.row] == 2, 1);
csS.movable(mv).patch = fr_patch(C, 'Femur', 'femur_r', pmF, 12);
csS.seedLoc(2,:) = pmF;
dS = fr_unpackX(csS, csS.xSeed);
[ptsS, bodS] = fr_locForPass(C, csS, dS, kin, 1);
csP = csS; csP.cross = csS.crossFor{1};
% world segments exactly as fr_obstacles builds them
exitRow = csP.cross(1);
nG = numel(qg.qList);
for i = 1:nG
    q = qg.qList{i};
    w = zeros(exitRow, 3);
    for r = 1:exitRow
        T = fr_bodyT(kin, q, bodS{r});
        w(r,:) = (T(1:3,1:3)*ptsS(r,:)' + T(1:3,4))';
    end
    if i == ceil(nG/2)
        d = segSeg(w(1,:), w(min(2,end),:), cap.p1, cap.p2);
        fprintf('pose %d: seg1-endpoint dist to capsule axis %.2f mm; cap r %.1f mm\n', i, d*1000, cap.r*1000);
        fprintf('seg1 w: (%.4f %.4f %.4f) -> (%.4f %.4f %.4f)\n', w(1,:), w(min(2,end),:));
        fprintf('cap p1 (%.4f %.4f %.4f) p2 (%.4f %.4f %.4f)\n', cap.p1, cap.p2);
    end
end
obs = fr_obstacles(C, csP, ptsS, bodS, kin, qg.qList, {env});
fprintf('fr_obstacles: rigid %.3f mm depthNorm %.3f maxMm %.2f\n', obs.rigidMargin*1000, obs.corridorDepthNorm, obs.corridorMaxMm);
function d = segSeg(p1, p2, q1, q2)
u = p2 - p1; v = q2 - q1; w0 = p1 - q1;
a = dot(u,u); b = dot(u,v); c = dot(v,v); d0 = dot(u,w0); e = dot(v,w0);
D = a*c - b*b;
if D < 1e-24
    sc = 0; tc = max(0, min(1, e/max(c, eps)));
else
    tc = max(0, min(1, (a*e - b*d0)/D));
    sc = max(0, min(1, (b*tc - d0)/a));
    tc = max(0, min(1, (b*sc - e)/max(c, eps)));
end
d = norm(p1 + sc*u - (q1 + tc*v));
end
