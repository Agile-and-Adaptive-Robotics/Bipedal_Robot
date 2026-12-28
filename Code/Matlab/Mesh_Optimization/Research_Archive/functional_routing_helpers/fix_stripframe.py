import io
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/routes/fr_muscleroute.m'
s = io.open(p, encoding='utf-8').read()
old = "function s = fr_stripFrame(n)\ns = strrep(strrep(strtrim(char(n.getTextContent())), '/bodyset/', ''), ...\n    '/jointset/', '');\ns = strrep(s, '/ground', 'ground');"
assert old in s, s[s.find('fr_stripFrame')-50:s.find('fr_stripFrame')+400]
new = old + """
% coordinates are addressed as /jointset/<joint>/<coord>: keep the LAST
% path segment (the bare coordinate name used as the q field)
sl = strfind(s, '/');
if ~isempty(sl)
    s = s(sl(end) + 1:end);
end"""
io.open(p, 'w', encoding='utf-8', newline='\n').write(s.replace(old, new))
print('ok')
