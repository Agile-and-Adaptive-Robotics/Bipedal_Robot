import io
p = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/demo/fr_cases.m'
s = io.open(p, encoding='utf-8').read()
a = "cs.txConfig = fr_txConfig([nBPA, 1], [1, 2], [1, 2], 'moving_via', ...\n    'moving_via', 'L');"
b = "cs.txConfig = fr_txConfig([nBPA, 1], [2, 1], [2, 1], 'moving_via', ...\n    'moving_via', 'L');"
assert a in s
s = s.replace(a, b)
a2 = "cs.txConfig = fr_txConfig([3, 1], [1, 2], [1, 2], 'moving_via', ...\n    'moving_via', 'L');"
b2 = "cs.txConfig = fr_txConfig([3, 1], [2, 1], [2, 1], 'moving_via', ...\n    'moving_via', 'L');"
assert a2 in s
s = s.replace(a2, b2)
io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('ok')
