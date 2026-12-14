"""Search the synapse groups that set joint timing, scored against the human landing pose.

    D:\\Anaconda\\envs\\myo\\python.exe tune.py <study> <trials> <workers> [base trial name] [rig json]

Base: Codex's stage-4 configuration, or a finished trial named on the command line. Every trial is one combined-model run;
its settings and measurements are appended to out\\tune_<study>.jsonl the moment it finishes. Smaller is better:
deficits against the human benchmark at landing (hip at least 27 deg flexed, knee at most 15 deg flexed, toe at least
440 mm ahead of the pelvis) and in the hip and knee ranges (58 and 65 deg), minus 20 when the evaluator accepts,
plus 60 for each cleared swing either foot has fewer than three of.
"""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import optuna

sys.path.insert(0, str(Path(__file__).resolve().parent))
import measure as M  # noqa: E402
import scorelib as SL  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
STUDY, NTRIALS, WORKERS = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
BASE_TRIAL = "rp_s4"
RIG = None
LOG = HERE.parent / "out" / f"tune_{STUDY}.jsonl"
BASE = json.loads((HERE / "runs" / BASE_TRIAL / "config.json").read_text(encoding="utf-8"))
BASE["experiment"].pop("trace_all", None)
BASE["experiment"]["trace_all"] = False


def edge_scale(p):
    return [["PF_HIP-F_", "PF_BI_JOINT_RECT_", p["hipF_to_RF"]], ["PF_BI_JOINT_RECT_", "MN_", p["RF_to_MN"]],
            ["PF_KNEE-E_", "PF_BI_JOINT_RECT_", p["kneeE_to_RF"]], ["PF_IN_BI_PAIR_HAM_", "PF_BI_JOINT_RECT_", p["BFPpair_to_RF"]],
            ["PF_KNEE-F_", "PF_BI_JOINT_HAM_", p["kneeF_to_BFP"]], ["PF_BI_JOINT_HAM_", "MN_", p["BFP_to_MN"]],
            ["PF_KNEE-F_", "MN_bifemsh_", p["kneeF_to_MN"]], ["PF_KNEE-", "PF_IN_KNEE-", p["knee_ghyp"]], ["PF_IN_KNEE-", "PF_KNEE-", p["knee_ghyp"]],
            ["PF_HIP-F_", "MN_", p["hipF_to_MN"]], ["PF_KNEE-E_", "MN_vas_", p["kneeE_to_MN"]]]


DISTS = {"hipF_to_RF": (1., 6.), "RF_to_MN": (1., 5.), "kneeE_to_RF": (.3, 2.), "BFPpair_to_RF": (.2, 1.5), "kneeF_to_BFP": (.3, 1.5),
         "BFP_to_MN": (.5, 1.5), "kneeF_to_MN": (.3, 1.2), "knee_ghyp": (.2, 1.), "hipF_to_MN": (1., 2.5), "kneeE_to_MN": (.7, 1.6)}


def suggest(t):
    return {k: t.suggest_float(k, lo, hi) for k, (lo, hi) in DISTS.items()}


mean, score = SL.mean, SL.score


def run(name, cfg):
    folder = HERE / "runs" / name
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "config.json"
    path.write_text(json.dumps(cfg, indent=1), encoding="utf-8")
    env = dict(os.environ, PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    with path.with_suffix(".log").open("w", encoding="utf-8") as f:
        code = subprocess.run([sys.executable, "-I", "-u", str(HERE / "combo_run.py"), str(path)], env=env, stdout=f, stderr=subprocess.STDOUT, cwd=folder).returncode
    return code


def objective(t):
    p = suggest(t)
    cfg = json.loads(json.dumps(BASE))
    cfg["experiment"]["edge_scale"] = edge_scale(p)
    if RIG:
        cfg["experiment"]["rig"] = dict(cfg["experiment"].get("rig") or {}, **RIG)
    name = f"{STUDY}_{t.number:03d}"
    t0 = time.time()
    # with TUNE_REUSE=1 a trial whose result file already exists is measured again instead of run again
    reuse = os.environ.get("TUNE_REUSE") == "1" and (HERE / "runs" / name / "config.result.json").exists()
    code = 0 if reuse else run(name, cfg)
    try:
        o = M.measure(HERE / "runs" / name / "config") if code == 0 else {"accepted": False, "error": f"exit {code}"}
    except Exception as exc:  # noqa: BLE001
        o = {"accepted": False, "error": repr(exc)[:120]}
    o["trial"] = name
    s, parts = score(o), SL.parts(o)
    with LOG.open("a", encoding="utf-8") as f:
        f.write(json.dumps(dict(number=t.number, score=s, parts=parts, params=p, wall_s=time.time() - t0, **{k: v for k, v in o.items() if k not in ("foot",)})) + "\n")
    print(f"{name} score {s:7.1f} accepted {o.get('accepted')} swings {o.get('swings')} knee {mean(o,'kneeland_')} hip {mean(o,'hipland_')} reach {mean(o,'reach_')} wall {time.time()-t0:.0f} s", flush=True)
    return s


if __name__ == "__main__":
    optuna.logging.set_verbosity(optuna.logging.WARNING)
    study = optuna.create_study(direction="minimize", study_name=STUDY)
    # an earlier result file given after the worker count is loaded as history, with the corrected score
    for path in [a for a in sys.argv[4:] if a.endswith(".jsonl")]:
        for line in Path(path).read_text(encoding="utf-8").splitlines():
            if line.strip():
                r = json.loads(line)
                study.add_trial(optuna.trial.create_trial(params=r["params"], distributions={k: optuna.distributions.FloatDistribution(lo, hi) for k, (lo, hi) in DISTS.items()}, value=SL.score(r)))
                if LOG.exists():
                    have = {json.loads(x)["trial"] for x in LOG.read_text(encoding="utf-8").splitlines() if x.strip()}
                else:
                    have = set()
                if r["trial"] not in have:
                    with LOG.open("a", encoding="utf-8") as f:
                        f.write(line.strip() + chr(10))
        print("history loaded from", path, "trials:", len(study.trials), flush=True)
    study.enqueue_trial({"hipF_to_RF": 1., "RF_to_MN": 1., "kneeE_to_RF": 1., "BFPpair_to_RF": 1., "kneeF_to_BFP": 1., "BFP_to_MN": 1., "kneeF_to_MN": 1., "knee_ghyp": 1., "hipF_to_MN": 1., "kneeE_to_MN": 1.})
    combo = dict(hipF_to_RF=3., RF_to_MN=3., kneeE_to_RF=1., BFPpair_to_RF=1., kneeF_to_BFP=1., BFP_to_MN=1., kneeF_to_MN=1., knee_ghyp=.35, hipF_to_MN=1., kneeE_to_MN=1.)
    study.enqueue_trial(combo)
    study.enqueue_trial({**combo, "hipF_to_RF": 5., "RF_to_MN": 4.})
    study.optimize(objective, n_trials=NTRIALS, n_jobs=WORKERS)
    b = study.best_trial
    print("BEST", b.number, b.value, json.dumps(b.params))
