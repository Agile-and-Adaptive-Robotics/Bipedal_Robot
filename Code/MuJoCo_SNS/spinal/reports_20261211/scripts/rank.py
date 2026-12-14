"""Rank the trials of a search from its result file.

    D:\\Anaconda\\envs\\myo\\python.exe rank.py <tune jsonl> [how many to list]

Prints the best trials with their synapse-group factors and measurements, then which factors separate the best
accepted trials from the rest (mean of each factor in both groups).
"""
import json
import sys

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, r"D:/temp/queue_20261211/combo")
import scorelib as SL  # noqa: E402

rows = [json.loads(line) for line in open(sys.argv[1], encoding="utf-8") if line.strip()]
howmany = int(sys.argv[2]) if len(sys.argv) > 2 else 12
for r in rows:
    r["logged_score"], r["score"] = r.get("score"), SL.score(r)
rows.sort(key=lambda r: r["score"])
print(f"{len(rows)} trials finished; {sum(bool(r.get('accepted')) for r in rows)} accepted; best score {rows[0]['score']:.1f}")


def mean(r, prefix):
    v = [r[k] for k in r if k.startswith(prefix) and r.get(k) is not None]
    return f"{np.mean(v):.0f}" if v else "-"


print(f"{'trial':16s} {'score':>6s} {'acc':>3s} {'swings':>5s} {'knee':>4s} {'hip':>4s} {'reach':>5s} {'step':>5s} {'travel':>6s} {'lean':>5s} | factors")
for r in rows[:howmany]:
    p = r["params"]
    print(f"{r['trial'][-16:]:16s} {r['score']:6.1f} {str(bool(r.get('accepted')))[:3]:>3s} {str(r.get('swings')):>5s} {mean(r,'kneeland_'):>4s} {mean(r,'hipland_'):>4s} "
          f"{mean(r,'reach_'):>5s} {mean(r,'steplen_'):>5s} {mean(r,'travel_m'):>6s} {mean(r,'lean_deg'):>5s} | " + " ".join(f"{k}={v:.2f}" for k, v in p.items()))
ok = [r for r in rows if r.get("accepted")]
if len(ok) >= 6:
    ok.sort(key=lambda r: r["score"])
    best, rest = ok[:max(3, len(ok) // 3)], ok[max(3, len(ok) // 3):]
    print("\naccepted trials: mean factor among the best third against the rest")
    for k in rows[0]["params"]:
        print(f"  {k:15s} best {np.mean([r['params'][k] for r in best]):5.2f}   rest {np.mean([r['params'][k] for r in rest]):5.2f}")
