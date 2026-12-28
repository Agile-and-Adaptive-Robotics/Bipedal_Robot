function dbg_class7()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
cases = fr_cases(C, kin);
cs = cases(strcmp({cases.name}, 'hip_flex_ext')); cs = cs(1);
d = fr_unpackX(cs, cs.xSeed);
qg = struct('passIdx', 1, 'qList', {cs.passes{1}.qStructs});
mech = fr_mechBuild(C, cs, d, kin, 'rigid', qg);
m = mech.cell;
mL = m.MuscleLength(1:mech.nG);
fprintf('mL col1: '); fprintf('%.4f ', mL); fprintf('\n');
fprintf('rest %.4f tendon %.4f fit %.4f Xi0eff %.5f KMAXrest %.5f\n', ...
    m.RestingL, m.TendonL, m.FittingLength, mech.xi0Eff, ...
    (m.RestingL - m.Kmax));
fprintf('s0 = rest-mL+tendon+2fit: '); fprintf('%.5f ', ...
    m.RestingL - mL + m.TendonL + 2 * m.FittingLength); fprintf('\n');
fprintf('sHi = %.5f  G = %g  nBPA = %g\n', ...
    (m.RestingL - m.Kmax) * ((m.RestingL - m.Kmax) / m.RestingL) / ...
    ((m.RestingL - m.Kmax) / m.RestingL), ...
    m.PulleyGain(m.ActiveCrossing), m.NPulleyBPA(m.ActiveCrossing));
fprintf('KMAXfrac = %.3f  sHi = %.5f\n', ...
    (m.RestingL - m.Kmax) / m.RestingL, ...
    ((m.RestingL - m.Kmax) / m.RestingL) * m.RestingL);
fprintf('RefIndex: %s\n', mat2str(m.RefIndex));
fprintf('deltaL(:,1): '); fprintf('%.4f ', mech.deltaL(:, 1)); fprintf('\n');
end
