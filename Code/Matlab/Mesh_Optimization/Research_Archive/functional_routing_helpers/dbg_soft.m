addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
if isfield(C, 'kinematics'); kin = C.kinematics; else; kin = fr_kinematics(C.osimStock); end
setenv('FR_TARGETS_SKIP', '1'); cln = onCleanup(@() setenv('FR_TARGETS_SKIP', ''));
cases = fr_cases(C, kin);
csDeep = cases(strcmp({cases.name}, 'hip_flex_ext')); csDeep = csDeep(1);
csSup = cases(strcmp({cases.name}, 'sar_layering')); csSup = csSup(1);
% solved deep design: use seed (geometry proof only)
qg = struct('passIdx', 1, 'qList', {csSup.passes{1}.qStructs});
dSeed = fr_unpackX(csDeep, csDeep.xSeed);
[~, metaD] = fr_mechBuild(C, csDeep, dSeed, kin, 'rigid', qg);
env = fr_envelope(C, csDeep, csDeep.xSeed, kin, csSup.passes{1}.qStructs, 'rigid');
cap = env.capsules{ceil(numel(env.capsules)/2)}(1);
fprintf('capsule kind=%s r=%.4f p1=(%.3f,%.3f,%.3f) p2=(%.3f,%.3f,%.3f)\n', cap.kind, cap.r, cap.p1, cap.p2);
% synthetic candidate: single segment ending ON the axis midpoint
mid = 0.5*(cap.p1 + cap.p2);
nU = size(metaD.loc, 1);
synthLoc = repmat(metaD.loc(1, :), nU, 1);
synthLoc(1, :) = cap.p1(1, :) * 0 + metaD.loc(1, :);
% build a case copy whose row-1..2 world points sit on the axis: instead
% simpler - call fr_obstacles with a hand-built loc through the same path
bodies = cell(1, nU); mask = csSup.rowUse{1}; absR = find(mask);
for u = 1:nU; bodies{u} = csSup.rowFrame{1}{absR(u)}; end
% place segment endpoints in WORLD directly by patching kin? Not possible;
% instead evaluate the sar seed and print its segment endpoints vs capsule
[x0s, ~] = fr_solveCase(C, csSup, kin, 'rigid', struct('quiet', true, 'budget', 5, 'envelopes', {{}}));
dS = fr_unpackX(csSup, x0s);
[~, metaS] = fr_mechBuild(C, csSup, dS, kin, 'rigid', qg);
obs = fr_obstacles(C, csSup, metaS.loc, bodies, kin, csSup.passes{1}.qStructs, {env});
fprintf('sar seed: rigid %.3f mm depthNorm %.3f maxMm %.2f which %s\n', obs.rigidMargin*1000, obs.corridorDepthNorm, obs.corridorMaxMm, obs.corridorWhich);
fprintf('sar row world points (pose 5):\n'); disp(segs5(0));
    function s = segs5(dummy) %#ok<DEFUNC>
        s = 0;
    end
