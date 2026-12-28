function dbg_obs()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
csDeep = cases(strcmp({cases.name}, 'hip_flex_ext')); csDeep = csDeep(1);
csSup = cases(strcmp({cases.name}, 'sar_layering')); csSup = csSup(1);
dDeep = fr_unpackX(csDeep, csDeep.xSeed);
envDeep = fr_envelope(C, csDeep, dDeep, kin, csSup.passes{1}.qStructs, 'rigid');
disp(class(envDeep)); disp(fieldnames(envDeep));
fprintf('capsules %d spheres %d\n', numel(envDeep.capsules), numel(envDeep.spheres));
qg = struct('passIdx', 1, 'qList', {csSup.passes{1}.qStructs});
d = fr_unpackX(csSup, csSup.xSeed);
[locP, bodP] = fr_locForPass(C, csSup, d, kin, 1);
csP = csSup; csP.cross = csSup.crossFor{1};
ob = fr_obstacles(C, csP, locP, bodP, kin, csSup.passes{1}.qStructs, {envDeep});
fprintf('envMargin class %s numel %d val %.4f\n', class(ob.envMargin), numel(ob.envMargin), ob.envMargin);
fprintf('c: '); fprintf('%.4f ', ob.c); fprintf('\n');
end
