function dbg_ml()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
% replicate fr_mLSeed for pose 1 vs the class's SegmentLengths
q = cs.passes{1}.qStructs{1};
T1 = cs.passes{1}.T1(kin, q);
T2 = cs.passes{1}.T2(kin, q);
crossV = cs.crossFor{1};
used = find(cs.rowUse{1});
P = zeros(numel(used), 3);
for u = 1:numel(used)
    rAbs = used(u);
    locr = cs.seedLoc(rAbs, :);
    ex = cs.rowExpr{1}{rAbs};
    if ~isempty(ex)
        locr = (ex(1:3, 1:3) * locr(:) + ex(1:3, 4))';
    end
    if u < crossV(1)
        P(u, :) = locr;
    elseif u < crossV(2)
        P(u, :) = (T1(1:3, 1:3) * locr(:) + T1(1:3, 4))';
    else
        pt = T2 * T1;
        P(u, :) = (pt(1:3, 1:3) * locr(:) + pt(1:3, 4))';
    end
end
fprintf('manual polyline: '); fprintf('%.4f ', P); fprintf('\n');
fprintf('seg lengths: '); fprintf('%.4f ', sqrt(sum(diff(P).^2, 2))); fprintf('\n');
fprintf('total %.4f\n', sum(sqrt(sum(diff(P).^2, 2))));
fprintf('crossFor = %s  nRows %d  used %s\n', mat2str(crossV), cs.nRows, mat2str(used));
end
