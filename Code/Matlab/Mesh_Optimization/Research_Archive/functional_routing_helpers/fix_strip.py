import io
base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'
p = base + 'kin/fr_kinematics.m'
s = io.open(p, encoding='utf-8').read()
old = "p = strrep(strrep(strtrim(char(s)), '/bodyset/', ''), '/jointset/', '');"
assert old in s
new = old + "\np = strrep(p, '/ground', 'ground');  % the ground body lives at /ground"
io.open(p, 'w', encoding='utf-8', newline='\n').write(s.replace(old, new))
print('kinematics ok')

p = base + 'routes/fr_muscleroute.m'
s = io.open(p, encoding='utf-8').read()
old = "function s = fr_stripFrame(n)\ns = strrep(strrep(strtrim(char(n.getTextContent())), '/bodyset/', ''), ...\n    '/jointset/', '');"
assert old in s, s[s.find('fr_stripFrame') - 20: s.find('fr_stripFrame') + 300]
new = old + "\ns = strrep(s, '/ground', 'ground');"
io.open(p, 'w', encoding='utf-8', newline='\n').write(s.replace(old, new))
print('muscleroute ok')
