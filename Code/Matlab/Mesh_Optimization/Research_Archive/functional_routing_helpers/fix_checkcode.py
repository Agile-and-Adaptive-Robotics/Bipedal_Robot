import io

base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'

def patch(p, old, new, must=True):
    s = io.open(base + p, encoding='utf-8').read()
    if old not in s:
        if must:
            raise AssertionError((p, old[:70]))
        print('skip (absent):', p, old[:50])
        return
    io.open(base + p, 'w', encoding='utf-8', newline='\n').write(s.replace(old, new))
    print('ok', p, '|', old[:50].replace('\n', ' '))

# --- fr_layeringProof L168: evalWall append is by-value (no effect) ---
patch('fr_layeringProof.m',
      'evalWall(end+1) = deepRepR.wallSeconds;\ndegradation = deepInfoR.fBest - fDeep;',
      'degradation = deepInfoR.fBest - fDeep;')

# --- fr_cases L259: nFem unused (crossFor uses firstTib) ---
patch('demo/fr_cases.m',
      "nFem = sum(cellfun(@(p) strcmp(p.body, 'femur_r'), rows));\n"
      "% pass A: genuine bi",
      "% pass A: genuine bi")

# --- fr_mechBuild L118: it initialized then loop always runs (rigid breaks
#     before using deltaRoute? deltaRoute IS used via xi0Eff) - view said
#     L118 = 'bendM = zeros(nG,1);' then 'it = 0;'? Actual L118: 'it = 0;'
patch('mech/fr_mechBuild.m', 'deltaRoute = 0;\nbendM = zeros(nG, 1);\nit = 0;',
      'deltaRoute = 0;\nbendM = zeros(nG, 1);')

# --- fr_objective L376: sc assigned twice in segSegDistMin (both branches)
#     the first sc (D<1e-24 branch) is dead per checkcode? Actually NASGU is
#     the final sc assignment overwritten by sc2 without use - restructure
#     to the standard closed form.
patch('obj/fr_objective.m',
      """if D < 1e-24
    sc = 0; tc = max(0, min(1, e / max(c, eps)));
else
    sc = max(0, min(1, (b * e - c * d0) / D));
    tc = max(0, min(1, (a * e - b * d0) / D));
    sc = max(0, min(1, (b * tc - d0) / max(a, eps)));
    tc = max(0, min(1, (b * sc - e) / max(c, eps)));
end""",
      """if D < 1e-24
    sc = 0;
    tc = max(0, min(1, e / max(c, eps)));
else
    sc = max(0, min(1, (b * e - c * d0) / D));
    tc = max(0, min(1, (a * e - b * d0) / D));
    den = a * c - b * b;
    if abs(den) > 1e-24
        sc = max(0, min(1, (b * tc - d0) / den));
        tc = max(0, min(1, (b * sc - e) / max(c, eps)));
    end
end""")

# --- fr_obstacles L127: sc2 unused in segSegDist (near-parallel branch) ---
patch('pack/fr_obstacles.m',
      """    sc = max(0, min(1, (b * e - c * d0) / D));
    tc = max(0, min(1, (a * e - b * d0) / D));
    sc2 = max(0, min(1, (b * tc - d0) / a));
    tc = max(0, min(1, (b * sc2 - e) / c));
    sc = sc2;""",
      """    sc = 0;
    tc = max(0, min(1, (a * e - b * d0) / D));
    tc = max(0, min(1, (b * tc - d0) / a));""")

# --- fr_unpackX DEFNU: live pragma (used cross-file by fr_layeringProof) ---
patch('demo/fr_unpackX.m',
      'function x = fr_packX(cs, design)',
      'function x = fr_packX(cs, design) %#ok<DEFNU>')

# --- MINV: inv -> backslash/slash ---
patch('kin/fr_bodyT.m', 'Tjfull = Xpo * Tj * inv(Xco);',
      'Tjfull = Xpo * Tj / Xco;')
patch('kin/fr_chainT.m', 'T = inv(Tt) * Tf;', 'T = Tt \\ Tf;')

# --- CCAT1: cell-of-cell rebuilds ---
patch('demo/fr_cases.m', "cs.stockMuscles = {stockMuscles{:}};",
      "cs.stockMuscles = stockMuscles;")
patch('demo/fr_targets.m', "target.muscles = {cs.stockMuscles{:}};",
      "target.muscles = cs.stockMuscles;")
