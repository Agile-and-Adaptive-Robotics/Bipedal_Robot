"""Escape condition and interrupt safety for the running search.

    D:\\Anaconda\\envs\\myo\\python.exe escape_watch.py <tune jsonl> <tag> <cap hh:mm>

Every 30 s it rewrites out\\best_<tag>.json (best trials so far, their synapse factors, folders and a replay spec).
It stops the search (by its own process ID and children only) when
  E1  an accepted trial scores 8 or less (knee within 15 deg of straight, hip at least 27 deg flexed, toe 440 mm ahead,
      trunk upright, at least three swings per foot), or
  E2  the best score has not improved by 10 % over the last 80 finished trials (after at least 30), or
  E3  300 trials have finished, or the wall clock passes the cap, or
  E4  the file out\\STOP_SEARCH exists (a stop order).
The measured work is on disk whatever happens: one line per finished trial in the result file, one folder per trial.
"""
import json
import subprocess
import sys
import time
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
result, tag, cap = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
out = result.parent
best_file = out / f"best_{tag}.json"
while True:
    rows = [json.loads(line) for line in result.read_text(encoding="utf-8").splitlines() if line.strip()] if result.exists() else []
    sys.path.insert(0, r"D:/temp/queue_20261211/combo")
    import scorelib as SL
    for r in rows:
        r["score"] = SL.score(r)
    rows.sort(key=lambda r: r["score"])
    if rows:
        best_file.write_text(json.dumps(dict(finished=len(rows), accepted=sum(bool(r.get("accepted")) for r in rows), time=time.strftime("%H:%M:%S"),
                                             best=[{k: r.get(k) for k in ("trial", "number", "score", "accepted", "swings", "params", "wall_s")} for r in rows[:8]],
                                             replay_spec=[{"name": "replay_best", "source": str(out.parent / "combo" / "runs" / rows[0]["trial"] / "config.json")}]), indent=1), encoding="utf-8")
    n = len(rows)
    reason = None
    if (out / "STOP_SEARCH").exists():
        reason = "E4 stop order"
    elif rows and rows[0]["score"] <= 8.0 and rows[0].get("accepted"):
        reason = f"E1 success: {rows[0]['trial']} score {rows[0]['score']:.1f}"
    elif n >= 300 or time.strftime("%H:%M") >= cap:
        reason = "E3 cap"
    elif n >= 30:
        older = [r["score"] for r in rows if r["number"] <= n - 81]
        if older and rows[0]["score"] > 0.9 * min(older):
            reason = f"E2 plateau: best {rows[0]['score']:.1f} against {min(older):.1f} more than 80 trials ago"
    if n == 0 and time.strftime("%H:%M") >= cap:
        reason = "E3 cap"
    if reason and n > 0:
        (out / f"ESCAPE_{tag}.txt").write_text(f"{time.strftime('%H:%M:%S')} {reason} after {n} trials; best {rows[0]['trial']} score {rows[0]['score']:.1f}\n", encoding="utf-8")
        cmd = "Get-CimInstance Win32_Process -Filter \"Name='python.exe'\" | Where-Object { $_.CommandLine -like '*tune.py " + tag + "*' } | Select-Object -ExpandProperty ProcessId"
        pids = subprocess.run(["powershell", "-NoProfile", "-Command", cmd], capture_output=True, text=True).stdout.split()
        for pid in pids:
            subprocess.run(["taskkill", "/PID", pid, "/T", "/F"], capture_output=True)
        (out / f"ESCAPE_{tag}.txt").write_text((out / f"ESCAPE_{tag}.txt").read_text(encoding="utf-8") + f"stopped process ids {pids}\n", encoding="utf-8")
        print("ESCAPE", reason, "pids", pids)
        sys.exit(0)
    time.sleep(30)
