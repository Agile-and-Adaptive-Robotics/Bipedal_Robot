function dbg_scan()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
for rest = [0.22 0.28 0.34]
    for tendon = [0.02 0.05 0.09 0.14]
        d = fr_unpackX(cs, cs.xSeed);
        d.L0 = rest; d.tendon = tendon;
        mech = fr_mechBuild(C, cs, d, kin, 'rigid', qg);
        Fmax = max(mech.FsingleBPA);
        Finf = mean(mech.PulleyInfeasible);
        Fslk = mean(mech.PulleySlack);
        fprintf('rest %.2f tendon %.2f | Fmax %.1f N | infeas %.2f slack %.2f | strain mid %.3f\n', ...
            rest, tendon, Fmax, Finf, Fslk, mech.strain_p(5));
    end
end
end
