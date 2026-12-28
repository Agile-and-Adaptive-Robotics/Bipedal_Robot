import io
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/kin/fr_splinemm.m'
s = io.open(p, encoding='utf-8').read()
old = """A = zeros(n);
b = zeros(n, 1);
A(1, 1) = 1; A(n, n) = 1;
for i = 2:n-1"""
new = """A = zeros(n);
b = zeros(n, 1);
% boundary conditions: OpenSim SimmSpline follows the classic
% Numerical-Recipes 'spline' with SECOND-DERIVATIVE = 0 at both ends
% (natural). (If a boundary-mode mismatch shows up in fr_validateKin,
% switch these two lines to not-a-knot: A(1,1)=0; b(1)=0; with row 2/ n-1
% modified per the standard not-a-knot construction.)
A(1, 1) = 1; A(n, n) = 1;
for i = 2:n-1"""
assert old in s
io.open(p, 'w', encoding='utf-8', newline='\n').write(s.replace(old, new))
print('annotated')
