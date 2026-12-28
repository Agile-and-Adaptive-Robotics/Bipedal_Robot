import io

def rd(p):
    return io.open(p, encoding='utf-8').read()

def wr(p, s):
    with io.open(p, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(s)

def sub(p, old, new, must=True):
    s = rd(p)
    if old not in s:
        if must:
            raise AssertionError((p, old[:70]))
        print('skip:', p, old[:50].replace('\n', ' '))
        return
    wr(p, s.replace(old, new))
    print('ok', p, '|', old[:50].replace('\n', ' '))

# fr_objective: cursor-based constraint accumulation
p = 'obj/fr_objective.m'
subs = [
 ("cvec(end+1) = -zmin; clabels{end+1} = 'centerline_z0';",
  "ci = ci + 1; cvec(ci) = -zmin; clabels{ci} = 'centerline_z0';"),
 ("    cvec(end+1) = -tipMin; clabels{end+1} = 'foot_occupancy_ban';",
  "    ci = ci + 1; cvec(ci) = -tipMin; clabels{ci} = 'foot_occupancy_ban';"),
 ("        cvec(end+1) = (sp.spanMax_m + sp.allowance_m - ...",
  "        ci = ci + 1;\n        cvec(ci) = (sp.spanMax_m + sp.allowance_m - ..."),
 ("        clabels{end+1} = sprintf('span_%s_pass%d', cs.spanKind, p);",
  "        clabels{ci} = sprintf('span_%s_pass%d', cs.spanKind, p);"),
 ("cvec(end+1) = infeasFrac; clabels{end+1} = 'tx_infeasible_cells';",
  "ci = ci + 1; cvec(ci) = infeasFrac; clabels{ci} = 'tx_infeasible_cells';"),
 ("cvec(end+1) = slackFrac; clabels{end+1} = 'tx_slack_cells';",
  "ci = ci + 1; cvec(ci) = slackFrac; clabels{ci} = 'tx_slack_cells';"),
 ("cvec(end+1) = elongViol; clabels{end+1} = 'strain_floor';",
  "ci = ci + 1; cvec(ci) = elongViol; clabels{ci} = 'strain_floor';"),
 ("    cvec(end+1) = (loadMax - cap) / cap;",
  "    ci = ci + 1; cvec(ci) = (loadMax - cap) / cap;"),
 ("    clabels{end+1} = sprintf('tackle_load_%s', cs.txConfig.tackleFamily);",
  "    clabels{ci} = sprintf('tackle_load_%s', cs.txConfig.tackleFamily);"),
 ("    cvec(end+1) = (revMax - cap) / cap;",
  "    ci = ci + 1; cvec(ci) = (revMax - cap) / cap;"),
 ("    clabels{end+1} = 'reversing_sheave_2T';",
  "    clabels{ci} = 'reversing_sheave_2T';"),
 ("cvec(end+1) = -obsBoneMin; clabels{end+1} = 'bone_exclusion';",
  "ci = ci + 1; cvec(ci) = -obsBoneMin; clabels{ci} = 'bone_exclusion';"),
 ("cvec(end+1) = -obsEnvMin; clabels{end+1} = 'retained_envelopes';",
  "ci = ci + 1; cvec(ci) = -obsEnvMin; clabels{ci} = 'retained_envelopes';"),
 ("viol = max(0, cvec);\nf = fObj + opts.penaltyScale * sum(viol);",
  "cvec = cvec(1:ci); clabels = clabels(1:ci);\n"
  "viol = max(0, cvec);\nf = fObj + opts.penaltyScale * sum(viol);"),
 ("tEval = tic;\n% ---- 0. objective spec (fresh read: iterable, never hardcoded) ----------",
  "tEval = tic;\n"
  "% constraint accumulator: generously preallocated, trimmed at the end\n"
  "% (max realistic count: 1 centerline + 1 foot + nPasses spans + 3 tx +\n"
  "%  2 tackle + 2 obstacles << 32)\n"
  "NC_MAX = 32;\n"
  "cvec = nan(NC_MAX, 1);\n"
  "clabels = cell(NC_MAX, 1);\n"
  "ci = 0;\n"
  "% ---- 0. objective spec (fresh read: iterable, never hardcoded) ----------"),
]
for old, new in subs:
    sub(p, old, new)

# fr_runLayered: cursor-based logs/envelopes
p = 'pack/fr_runLayered.m'
subs2 = [
 ("envelopes = {};",
  "envelopes = cell(1, numel(sched.scheduledIds));\nenvCount = 0;"),
 ("    envelopes{end+1} = env; %#ok<AGROW>",
  "    envCount = envCount + 1; envelopes{envCount} = env;"),
 ("result.log = {};",
  "result.log = cell(numel(sched.scheduledIds) * (1 + opts.rounds), 1);\nlogCount = 0;"),
 ("    result.log{end+1} = sprintf(\n        'PASS1 %s (id %d, %s): f %.4f (viol %.2e)', cname, id,\n        sched.region{s}, info.fBest, rep.violation);",
  "    logCount = logCount + 1;\n    result.log{logCount} = sprintf(\n        'PASS1 %s (id %d, %s): f %.4f (viol %.2e)', cname, id,\n        sched.region{s}, info.fBest, rep.violation);"),
 ("    roundLog = {};", "roundLog = cell(numel(sched.scheduledIds), 1);\n    rlCount = 0;"),
 ("            roundLog{end+1} = sprintf(\n                'REFINE r%d %s (id %d): f %.4f -> %.4f (accepted)',",
  "            rlCount = rlCount + 1;\n            roundLog{rlCount} = sprintf(\n                'REFINE r%d %s (id %d): f %.4f -> %.4f (accepted)',"),
 ("            roundLog{end+1} = sprintf(\n                ['REFINE r%d %s (id %d): f %.4f -> %.4f REJECTED ' ...",
  "            rlCount = rlCount + 1;\n            roundLog{rlCount} = sprintf(\n                ['REFINE r%d %s (id %d): f %.4f -> %.4f REJECTED ' ..."),
 ("    result.log{end+1} = strjoin(roundLog, ' | ');",
  "    logCount = logCount + 1;\n    result.log{logCount} = strjoin(roundLog, ' | ');"),
]
for old, new in subs2:
    sub(p, old, new)
print('phase 2 done')
