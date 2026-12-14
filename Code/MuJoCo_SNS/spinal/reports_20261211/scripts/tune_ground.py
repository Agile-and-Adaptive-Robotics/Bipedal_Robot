"""Step 3 of the method: ground-contact afferents. Search of the contact gains on the ground with everything else fixed.

    D:\\Anaconda\\envs\\myo\\python.exe tune_ground.py <study> <trials> <workers> <base trial name>

The base trial is a coupled stage-4 trial that carries the deafferented timing design and the in-air sensory gains. Every
trial changes only contact afferents: the heel, toe, toe-dorsiflexion and load sensory synapses (x0 to 2 each), the
cross-contact gain (0 to 12) and its event amplitude (0 to 4). Score: groundscore.py (reach, touchdown pose, step
length, ranges, duty, cycle time, accepted), smaller is better.
Escape: E1 score 15 or less; E2 no 10 % gain over the last 18 trials after 36; E3 trial count or the cap time hh:mm from
the environment variable TUNE_CAP; E4 the file out\\STOP_GROUND exists. Results append to out\\tune_ground_<study>.jsonl;
out\\best_ground_<study>.json is rewritten after every batch.
"""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import optuna

sys.path.insert(0, str(Path(__file__).resolve().parent))
import groundscore as G  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
STUDY, NTRIALS, WORKERS = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
BASE_TRIAL = sys.argv[4]
LOG = OUT / f"tune_ground_{STUDY}.jsonl"
BEST = OUT / f"best_ground_{STUDY}.json"
STOP = OUT / "STOP_GROUND"
BASE = json.loads((HERE / "runs" / BASE_TRIAL / "config.json").read_text(encoding="utf-8"))
GROUPS = {"heel": ["HEEL_"], "toe": ["TOE_"], "toedf": ["TOEDF_"], "load": ["LOAD_"]}
DISTS = {"heel": (0., 2.), "toe": (0., 2.), "toedf": (0., 2.), "load": (0., 2.), "cross": (0., 12.), "amp": (0., 4.)}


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
    edges = [e for e in cfg["experiment"].get("edge_scale", []) if e[0] not in ("HEEL_", "TOE_", "TOEDF_", "LOAD_")]
    for key, pres in GROUPS.items():
        edges += [[pre, "", p[key], ""] for pre in pres]
    cfg["experiment"]["edge_scale"] = edges
    cfg["cross_contact_gain"] = p["cross"]
    cfg["cross_contact_event_amplitude"] = p["amp"]
    name = f"{STUDY}_{t.number:03d}"
    t0 = time.time()
    reuse = os.environ.get("TUNE_REUSE") == "1" and (HERE / "runs" / name / "config.result.json").exists()
    code = 0 if reuse else run(name, cfg)
    try:
        o = G.measure(str(HERE / "runs" / name / "config")) if code == 0 else dict(swings="0/0")
    except Exception as exc:  # noqa: BLE001
        o = dict(swings="0/0", error=repr(exc)[:120])
    o["trial"] = name
    s, parts = G.score(o), G.parts(o)
    with LOG.open("a", encoding="utf-8") as f:
        f.write(json.dumps(dict(number=t.number, score=s, parts=parts, params=p, wall_s=time.time() - t0,
                                **{k: v for k, v in o.items() if k != "foot"})) + "\n")
    print(f"{name} score {s:7.1f} accepted {o.get('accepted')} swings {o.get('swings')} travel {o.get('travel_m')} step {G.mean(o, 'steplen_')} "
          f"reach {G.mean(o, 'reach_')} knee {G.mean(o, 'kneeland_')} wall {time.time() - t0:.0f} s", flush=True)
    return s


if __name__ == "__main__":
    optuna.logging.set_verbosity(optuna.logging.WARNING)
    study = optuna.create_study(direction="minimize", study_name=STUDY)
    base = dict(heel=1., toe=1., toedf=1., load=1., cross=float(BASE.get("cross_contact_gain", 6.)), amp=float(BASE.get("cross_contact_event_amplitude", 2.)))
    study.enqueue_trial(base)
    study.enqueue_trial(dict(base, cross=0., amp=0.))
    study.enqueue_trial(dict(base, cross=3., amp=1.))
    study.enqueue_trial(dict(base, heel=.5, toe=.5))
    cap = os.environ.get("TUNE_CAP", "23:59")
    reason, rows, last_best, last_gain = None, [], 1e9, 0
    for start in range(0, NTRIALS, WORKERS):
        study.optimize(objective, n_trials=min(WORKERS, NTRIALS - start), n_jobs=WORKERS)
        rows = sorted((dict(number=t.number, value=t.value, params=t.params) for t in study.trials if t.value is not None), key=lambda r: r["value"])
        done = len(rows)
        BEST.write_text(json.dumps(dict(finished=done, time=time.strftime("%H:%M:%S"), best=rows[:10], base_trial=BASE_TRIAL), indent=1), encoding="utf-8")
        print(f"{time.strftime('%H:%M:%S')} {done} trials, best {rows[0]['value']:.1f} (trial {rows[0]['number']})", flush=True)
        if STOP.exists():
            reason = "E4 stop file"
        elif rows[0]["value"] <= 15.:
            reason = f"E1 score {rows[0]['value']:.1f}"
        elif done >= NTRIALS or time.strftime("%H:%M") >= cap:
            reason = "E3 trial count or cap time"
        elif done >= 36:
            if rows[0]["value"] < .9 * last_best:
                last_best, last_gain = rows[0]["value"], done
            elif done - last_gain >= 18:
                reason = "E2 no 10 % gain over the last 18 trials"
        if reason:
            break
    (OUT / f"ESCAPE_ground_{STUDY}.txt").write_text(f"{time.strftime('%H:%M:%S')} {reason} after {done} trials; best {rows[0]['number']} score {rows[0]['value']:.1f}\n", encoding="utf-8")
    print("BEST", json.dumps(rows[0]), reason, flush=True)
