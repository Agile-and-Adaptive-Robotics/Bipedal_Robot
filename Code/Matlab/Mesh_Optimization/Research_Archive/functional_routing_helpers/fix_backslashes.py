import io
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/fr_layeringProof.m'
s = io.open(p, encoding='utf-8').read()
BS = chr(92)
bad = BS + BS + 'n'      # double backslash + n  -> prints literal \n
good = BS + 'n'          # single backslash + n  -> newline
n = s.count(bad)
s = s.replace(bad, good)
io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('replaced', n, 'double-backslash-n escapes')
