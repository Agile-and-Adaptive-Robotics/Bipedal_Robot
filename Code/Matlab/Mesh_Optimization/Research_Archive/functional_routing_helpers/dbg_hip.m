function dbg_hip()
addpath('D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103');
C = fr_setup();
kin = fr_kinematics(C.osimStock);
hipPivot = [-0.0707, -0.0661, 0.0835];
q = kin.qDefault;
q.hip_flexion_r = 30 * pi / 180;
T1 = hipT(q, hipPivot);
T2 = eye(4);
fprintf('T1 %dx%d  T2 %dx%d\n', size(T1), size(T2));
Tm = T2 * T1;
fprintf('Tm %dx%d\n', size(Tm));
p = (Tm(1:3, 1:3) * [1; 2; 3] + Tm(1:3, 4))';
fprintf('p ok [%s]\n', mat2str(p, 3));
end
function T = hipT(q, pivot)
R = rotAxis([0; 0; 1], q.hip_flexion_r) * rotAxis([0; 1; 0], q.hip_rotation_r);
T = eye(4);
T(1:3, 1:3) = R;
T(1:3, 4) = pivot(:);
end
function R = rotAxis(axis, theta)
a = axis(:) / norm(axis);
K = [0, -a(3), a(2); a(3), 0, -a(1); -a(2), a(1), 0];
R = eye(3) + sin(theta) * K + (1 - cos(theta)) * (K * K);
end
