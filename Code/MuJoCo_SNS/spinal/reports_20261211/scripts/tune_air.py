"""Step 2 of the method: in-air afferents. Search of the sensory gains on the body with the step 1 synapses fixed.

    D:\\Anaconda\\envs\\myo\\python.exe tune_air.py <study> <trials> <workers> <base trial name>

The base trial is a coupled stage-2 trial that already carries the deafferented timing design (in air, sensory input on).
Every trial rescales groups of sensory synapses of that trial's configuration; nothing central changes. Score: joint
timing and touchdown pose against the human swing (airscore.py), smaller is better.
Escape: E1 score 14 or less; E2 no 10 % gain over the last 20 trials after 40; E3 trial count or the cap time hh:mm from
the environment variable TUNE_CAP; E4 the file out\\STOP_AIR exists. Results append to out\\tune_air_<study>.jsonl, one line
per finished trial; out\\best_air_<study>.json is rewritten after every batch.
"""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import optuna

sys.path.insert(0, str(Path(__file__).resolve().parent))
import airscore as A  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
STUDY, NTRIALS, WORKERS = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
BASE_TRIAL = sys.argv[4]
LOG = OUT / f"tune_air_{STUDY}.jsonl"
BEST = OUT / f"best_air_{STUDY}.json"
STOP = OUT / "STOP_AIR"
BASE = json.loads((HERE / "runs" / BASE_TRIAL / "config.json").read_text(encoding="utf-8"))
GROUPS = {"ia": [["Ia_", ""]], "ii": [["II_", ""]], "iain": [["IaIN_", ""], ["IIIN_", ""]],
          "ib": [["Ib_", ""], ["IBIN_", ""], ["IBEXC_", ""]], "iix": [["IIX_", ""]], "pt": [["PT_", ""], ], "af": [["HUNT_AF_", ""]]}
CUT = ("Ia_", "II_", "IaIN_", "IIIN_", "Ib_", "IBIN_", "IBEXC_", "IIX_", "PT_", "HUNT_AF_")
DISTS = {"ia": (0., 2.), "ii": (0., 2.), "iain": (0., 2.), "ib": (0., 2.), "iix": (0., 2.), "pt": (0., 2.), "af": (0., 2.)}


def run(name, cfg):
    folder = HERE / "runs" / name
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "config.json"
    path.write_text(json.dumps(cfg, indent=1), encoding="utf-8")
    env = dict(os.environ, PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    with path.with_suffix(".log").open("w", encoding="utf-8") as f:
        return subprocess.run([sys.executable, "-I", "-u", str(HERE / "combo_run.py"), str(path)], env=env, stdout=f, stderr=subprocess.STDOUT, cwd=folder).returncode


def objective(t):
    p = {k: t.suggest_float(k, lo, hi) for k, (lo, hi) in DISTS.items()}
    cfg = json.loads(json.dumps(BASE))
    edges = [e for e in cfg["experiment"].get("edge_scale", []) if e[0] not in CUT]
    for key, pairs in GROUPS.items():
        edges += [[pre, post, p[key], ""] for pre, post in pairs]
    cfg["experiment"]["edge_scale"] = edges
    name = f"{STUDY}_{t.number:03d}"
    t0 = time.time()
    reuse = os.environ.get("TUNE_REUSE") == "1" and (HERE / "runs" / name / "config.result.json").exists()
    code = 0 if reuse else run(name, cfg)
    try:
        o = A.measure(str(HERE / "runs" / name / "config")) if code == 0 else dict(cycles=0)
    except Exception as exc:  # noqa: BLE001
        o = dict(cycles=0, error=repr(exc)[:120])
    o["trial"] = name
    s, parts = A.score(o), A.parts(o)
    with LOG.open("a", encoding="utf-8") as f:
        f.write(json.dumps(dict(number=t.number, score=s, parts=parts, params=p, wall_s=time.time() - t0, **o)) + "\n")
    print(f"{name} score {s:7.1f} cycles {o.get('cycles')} hip {o.get('hip_flex_phase')} %{o.get('hip_flex_phase')} / {o.get('hip_ext_phase')} knee {o.get('knee_flex_phase')} "
          f"at0 hip {o.get('hip0')} knee {o.get('knee0')} wall {time.time() - t0:.0f} s", flush=True)
    return s


if __name__ == "__main__":
    optuna.logging.set_verbosity(optuna.logging.WARNING)
    study = optuna.create_study(direction="minimize", study_name=STUDY)
    study.enqueue_trial(dict(ia=0., ii=0., iain=0., ib=0., iix=1., pt=1., af=0.))      # the two families that throw the hip off, cut
    study.enqueue_trial(dict(ia=0., ii=0., iain=0., ib=0., iix=0., pt=0., af=0.))     # every sensory synapse cut
    study.enqueue_trial(dict(ia=1., ii=1., iain=0., ib=1., iix=1., pt=1., af=1.))
    study.enqueue_trial(dict(ia=1., ii=1., iain=1., ib=1., iix=1., pt=1., af=0.))
    study.enqueue_trial(dict(ia=.5, ii=.5, iain=.3, ib=1., iix=1., pt=1., af=.3))
    study.enqueue_trial(dict(ia=1., ii=1., iain=1., ib=1., iix=1., pt=1., af=1.))
    cap = os.environ.get("TUNE_CAP", "23:59")
    reason, best, last_best, last_gain = None, 1e9, 1e9, 0
    for start in range(0, NTRIALS, WORKERS):
        study.optimize(objective, n_trials=min(WORKERS, NTRIALS - start), n_jobs=WORKERS)
        rows = sorted((dict(number=t.number, value=t.value, params=t.params) for t in study.trials if t.value is not None), key=lambda r: r["value"])
        done = len(rows)
        BEST.write_text(json.dumps(dict(finished=done, time=time.strftime("%H:%M:%S"), best=rows[:10], base_trial=BASE_TRIAL), indent=1), encoding="utf-8")
        print(f"{time.strftime('%H:%M:%S')} {done} trials, best {rows[0]['value']:.1f} (trial {rows[0]['number']})", flush=True)
        if STOP.exists():
            reason = "E4 stop file"
        elif rows[0]["value"] <= 14.:
            reason = f"E1 score {rows[0]['value']:.1f}"
        elif done >= NTRIALS or time.strftime("%H:%M") >= cap:
            reason = "E3 trial count or cap time"
        elif done >= 40:
            if rows[0]["value"] < .9 * last_best:
                last_best, last_gain = rows[0]["value"], done
            elif done - last_gain >= 20:
                reason = "E2 no 10 % gain over the last 20 trials"
        if reason:
            break
    (OUT / f"ESCAPE_air_{STUDY}.txt").write_text(f"{time.strftime('%H:%M:%S')} {reason} after {done} trials; best {rows[0]['number']} score {rows[0]['value']:.1f}\n", encoding="utf-8")
    print("BEST", json.dumps(rows[0]), reason, flush=True)
