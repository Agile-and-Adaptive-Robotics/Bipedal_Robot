import io, re

base = 'D:/GitHub/Bipedal_Robot/Code/Matlab/Mesh_Optimization/Functional_Routing_20261027/campaign_20261103/'

def rd(p):
    return io.open(base + p, encoding='utf-8').read()

def wr(p, s):
    io.open(base + p, 'w', encoding='utf-8', newline='\n').write(s)

def sub(p, old, new, cnt=1):
    s = rd(p)
    assert s.count(old) == cnt, (p, cnt, s.count(old), old[:60])
    wr(p, s.replace(old, new))
    print('ok', p, '|', old[:55].replace('\n', ' '))

# ---- fr_layeringProof ----
sub('fr_layeringProof.m', "oq = struct('quiet', true);\n", "")
sub('fr_layeringProof.m',
    "fprintf(['  corridor seed: envelope margin %.3f mm (%s)\\n'], ...",
    "fprintf('  corridor seed: envelope margin %.3f mm (%s)\\n', ...")
sub('fr_layeringProof.m',
    "fprintf(['  bone-only optimum: envelope margin %.3f mm (%s), f %.4f\\n'], ...",
    "fprintf('  bone-only optimum: envelope margin %.3f mm (%s), f %.4f\\n', ...")
sub('fr_layeringProof.m',
    "evalWall(end+1) = repRef.wallSeconds;",
    "evalWall(end+1) = repRef.wallSeconds; %#ok<AGROW>")
sub('fr_layeringProof.m',
    "[~, deepRepR, deepInfoR] = fr_solveCase(C, csDeep, kin, 'rigid', sDeepR);",
    "[~, ~, deepInfoR] = fr_solveCase(C, csDeep, kin, 'rigid', sDeepR);")

# ---- fr_sensitivity_gate ----
sub('fr_sensitivity_gate.m',
    "fprintf(['  var %2d [%s]: dGeom %.4f mm, df %.3e, dc %.3e -> %s\\n'], ...",
    "fprintf('  var %2d [%s]: dGeom %.4f mm, df %.3e, dc %.3e -> %s\\n', ...")
sub('fr_sensitivity_gate.m',
    "[bestB, repB, infoB] = fr_solveCase(C, csA, kin, 'rigid', so);",
    "[bestB, ~, infoB] = fr_solveCase(C, csA, kin, 'rigid', so);")
sub('fr_sensitivity_gate.m',
    "fprintf(['  evaluations measured: %d | median %.3f s | mean %.3f s\\n'], ...",
    "fprintf('  evaluations measured: %d | median %.3f s | mean %.3f s\\n', ...")
for old, new in [
    ("evalWall(end+1) = rp.wallSeconds;", "evalWall(end+1) = rp.wallSeconds; %#ok<AGROW>"),
    ("evalWall(end+1) = rm.wallSeconds;", "evalWall(end+1) = rm.wallSeconds; %#ok<AGROW>"),
    ("evalWall(end+1) = repR.wallSeconds;", "evalWall(end+1) = repR.wallSeconds; %#ok<AGROW>"),
    ("evalWall(end+1) = repC.wallSeconds;", "evalWall(end+1) = repC.wallSeconds; %#ok<AGROW>"),
    ("evalWall(end+1) = repS.wallSeconds;", "evalWall(end+1) = repS.wallSeconds; %#ok<AGROW>"),
]:
    sub('fr_sensitivity_gate.m', old, new, cnt=0) if False else None
s = rd('fr_sensitivity_gate.m')
n = 0
for frag in ["evalWall(end+1) = rp.wallSeconds;",
             "evalWall(end+1) = rm.wallSeconds;",
             "evalWall(end+1) = repR.wallSeconds;",
             "evalWall(end+1) = repC.wallSeconds;",
             "evalWall(end+1) = repS.wallSeconds;"]:
    while frag + "\n" in s and "%#ok" not in s.split(frag + "\n")[0].split("\n")[-1]:
        head, tail = s.split(frag + "\n", 1)
        prefix_last = head.split("\n")[-1]
        if "%#ok" in prefix_last:
            break
        s = head + frag + " %#ok<AGROW>\n" + tail
        n += 1
        break
wr('fr_sensitivity_gate.m', s)
print('gate evalWall pragmas:', n)

# ---- fr_identities: unused params -> ~ ----
sub('fr_identities.m',
    'function out = fr_identities(C, cs, kin, oq, evalWall)',
    'function out = fr_identities(C, cs, kin, ~, ~)')

# ---- fr_cases hip builder: kin unused (continuation line) ----
sub('demo/fr_cases.m',
 "function cs = fr_buildHipCase(~, kin, route, group, mapId, stockMuscles, ...\n"
 "    diaStr, nBPA, caseName, coord1, coord2, th1, th2, region)",
 "function cs = fr_buildHipCase(~, ~, route, group, mapId, stockMuscles, ...\n"
 "    diaStr, nBPA, caseName, coord1, coord2, th1, th2, region)")

# ---- fr_targets: C unused? It uses C.osimStock... keep; check says L39 CCAT1 fixed already; skip.

# ---- fr_diameterCheck: C unused? It uses C.maxContractionPct/C.diameterEndpoints -> keep.
print('done')
