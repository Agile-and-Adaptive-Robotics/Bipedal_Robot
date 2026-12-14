"""tune.py: one corrected score (scorelib), history from an earlier result file, sampler ranges shared with the history."""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
p = Path(r"D:/temp/queue_20261211/combo/tune.py")
s = p.read_text(encoding="utf8")


def sub(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:60])
    s = s.replace(old, new)


sub("import measure as M  # noqa: E402\n", "import measure as M  # noqa: E402\nimport scorelib as SL  # noqa: E402\n")
sub('''def suggest(t):
    return {"hipF_to_RF": t.suggest_float("hipF_to_RF", 1., 6.), "RF_to_MN": t.suggest_float("RF_to_MN", 1., 5.),
            "kneeE_to_RF": t.suggest_float("kneeE_to_RF", .3, 2.), "BFPpair_to_RF": t.suggest_float("BFPpair_to_RF", .2, 1.5),
            "kneeF_to_BFP": t.suggest_float("kneeF_to_BFP", .3, 1.5), "BFP_to_MN": t.suggest_float("BFP_to_MN", .5, 1.5),
            "kneeF_to_MN": t.suggest_float("kneeF_to_MN", .3, 1.2), "knee_ghyp": t.suggest_float("knee_ghyp", .2, 1.),
            "hipF_to_MN": t.suggest_float("hipF_to_MN", 1., 2.5), "kneeE_to_MN": t.suggest_float("kneeE_to_MN", .7, 1.6)}
''', '''DISTS = {"hipF_to_RF": (1., 6.), "RF_to_MN": (1., 5.), "kneeE_to_RF": (.3, 2.), "BFPpair_to_RF": (.2, 1.5), "kneeF_to_BFP": (.3, 1.5),
         "BFP_to_MN": (.5, 1.5), "kneeF_to_MN": (.3, 1.2), "knee_ghyp": (.2, 1.), "hipF_to_MN": (1., 2.5), "kneeE_to_MN": (.7, 1.6)}


def suggest(t):
    return {k: t.suggest_float(k, lo, hi) for k, (lo, hi) in DISTS.items()}
''')
# the local score and mean are replaced by the shared, corrected ones
a = s.index("def mean(o, prefix):")
b = s.index("def run(name, cfg):")
s = s[:a] + "mean, score = SL.mean, SL.score\n\n\n" + s[b:]
sub('''    optuna.logging.set_verbosity(optuna.logging.WARNING)
    study = optuna.create_study(direction="minimize", study_name=STUDY)
''', '''    optuna.logging.set_verbosity(optuna.logging.WARNING)
    study = optuna.create_study(direction="minimize", study_name=STUDY)
    # an earlier result file given after the worker count is loaded as history, with the corrected score
    for path in [a for a in sys.argv[4:] if a.endswith(".jsonl")]:
        for line in Path(path).read_text(encoding="utf-8").splitlines():
            if line.strip():
                r = json.loads(line)
                study.add_trial(optuna.trial.create_trial(params=r["params"], distributions={k: optuna.distributions.FloatDistribution(lo, hi) for k, (lo, hi) in DISTS.items()}, value=SL.score(r)))
        print("history loaded from", path, "trials:", len(study.trials), flush=True)
''')
sub('''BASE_TRIAL = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != "-" else "rp_s4"
RIG = json.loads(sys.argv[5]) if len(sys.argv) > 5 else None''', '''BASE_TRIAL = "rp_s4"
RIG = None''')
p.write_text(s, encoding="utf8")
print("tune.py patched")

# rank.py: rank by the corrected score, computed from the logged measurements
p = Path(r"D:/temp/queue_20261211/tools/rank.py")
s = p.read_text(encoding="utf8")
sub('''rows = [json.loads(line) for line in open(sys.argv[1], encoding="utf-8") if line.strip()]
howmany = int(sys.argv[2]) if len(sys.argv) > 2 else 12
rows.sort(key=lambda r: r["score"])''', '''sys.path.insert(0, r"D:/temp/queue_20261211/combo")
import scorelib as SL  # noqa: E402

rows = [json.loads(line) for line in open(sys.argv[1], encoding="utf-8") if line.strip()]
howmany = int(sys.argv[2]) if len(sys.argv) > 2 else 12
for r in rows:
    r["logged_score"], r["score"] = r.get("score"), SL.score(r)
rows.sort(key=lambda r: r["score"])''')
p.write_text(s, encoding="utf8")
print("rank.py patched")

# escape_watch.py: the corrected score decides
p = Path(r"D:/temp/queue_20261211/tools/escape_watch.py")
s = p.read_text(encoding="utf8")
sub('''    rows.sort(key=lambda r: r["score"])
    if rows:''', '''    sys.path.insert(0, r"D:/temp/queue_20261211/combo")
    import scorelib as SL
    for r in rows:
        r["score"] = SL.score(r)
    rows.sort(key=lambda r: r["score"])
    if rows:''')
p.write_text(s, encoding="utf8")
print("escape_watch.py patched")
