"""Run combined-model trials from a spec.

    D:\\Anaconda\\envs\\myo\\python.exe launch.py <spec json> [workers]

Spec: a JSON list of {"name": trial name, "source": config json to copy (default cs_all_010),
"set": {top-level key: value}, "exp": {experiment key: value}, "rig": {rig settings}}.
Writes runs/<name>/config.json and refuses an existing trial. Progress goes to status.txt.
"""
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
BASE = Path(r"D:/temp/queue_20261210/connected_true/cs_all_010.json")
spec = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
workers = int(sys.argv[2]) if len(sys.argv) > 2 else 5


def case(job):
    folder = HERE / "runs" / job["name"]
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "config.json"
    if path.exists():
        raise RuntimeError("existing trial " + str(path))
    cfg = json.loads(Path(job.get("source") or BASE).read_text(encoding="utf-8"))
    for key in ("verification_capture", "verification_sparse_currents"):
        cfg.pop(key, None)
    cfg.setdefault("experiment", {})
    cfg["experiment"]["trace_all"] = bool(job.get("trace", True))
    cfg.update(job.get("set") or {})
    cfg["experiment"].update(job.get("exp") or {})
    if job.get("rig"):
        cfg["experiment"]["rig"] = dict(cfg["experiment"].get("rig") or {}, **job["rig"])
    path.write_text(json.dumps(cfg, indent=1), encoding="utf-8")
    return path


def run(path):
    env = dict(os.environ, PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    t0 = time.time()
    with path.with_suffix(".log").open("w", encoding="utf-8") as f:
        code = subprocess.run([sys.executable, "-I", "-u", str(HERE / "combo_run.py"), str(path)], env=env, stdout=f, stderr=subprocess.STDOUT, cwd=path.parent).returncode
    return f"{path.parent.name} exit {code} in {time.time() - t0:.0f} s"


paths = [case(job) for job in spec]
with (HERE / "status.txt").open("a", encoding="utf-8") as status:
    status.write(f"START {time.strftime('%H:%M:%S')} {len(paths)} trials, {workers} workers\n")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for message in pool.map(run, paths):
            status.write(message + "\n"); status.flush()
    status.write(f"END {time.strftime('%H:%M:%S')}\n")
print("BATCH_DONE")
