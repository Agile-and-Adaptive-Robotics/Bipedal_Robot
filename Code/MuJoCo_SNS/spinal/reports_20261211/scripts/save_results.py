"""Copy the campaign's results of record into the repository.

    D:\\Anaconda\\python.exe save_results.py
"""
import json
import shutil
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
Q = Path(r"D:\temp\queue_20261211")
R = Path(r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\reports_20261211")
for sub in ("", "figures", "configs", "scripts"):
    (R / sub).mkdir(parents=True, exist_ok=True)
for f in ("CHECKPOINT.md", "GOAL.md"):
    shutil.copyfile(Q / f, R / f)
for stem in ("app_combined_overlay", "app_combined_neural_air", "app_combined_neural_ground"):
    for ext in (".pdf", ".png"):
        shutil.copyfile(Q / "results" / (stem + ext), R / "figures" / (stem + ext))
shutil.copyfile(Q / "results" / "walk_no_lift.gif", R / "figures" / "walk_no_lift.gif")
for f in sorted((Q / "combo").glob("*.json")):
    if f.name.startswith(("spec_", "trunk", "contact", "tether", "record", "a47")):
        shutil.copyfile(f, R / "configs" / f.name)
for f in ("best_timing_t2.json", "best_air_air2.json", "ESCAPE_timing_t2.txt", "ESCAPE_air_air2.txt", "prc_base.txt", "prc_261.txt", "contact_wiring_stage4.txt"):
    if (Q / "out" / f).exists():
        shutil.copyfile(Q / "out" / f, R / "configs" / f)
for f in sorted((Q / "combo").glob("*.py")) + sorted((Q / "tools").glob("*.py")):
    shutil.copyfile(f, R / "scripts" / f.name)
trials = sorted(x.name for x in (Q / "combo" / "runs").iterdir() if (x / "config.result.json").exists())
(R / "configs" / "trial_index.json").write_text(json.dumps(dict(trial_folder=r"D:\temp\queue_20261211\combo\runs", trials=trials), indent=1), encoding="utf-8")
total = sum(f.stat().st_size for f in R.rglob("*") if f.is_file())
print(R, "| files", sum(1 for f in R.rglob("*") if f.is_file()), "| MB", round(total / 1e6, 2), "| trials", len(trials))
