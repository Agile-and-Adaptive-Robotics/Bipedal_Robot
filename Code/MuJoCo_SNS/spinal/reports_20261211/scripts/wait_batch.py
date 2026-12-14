"""Wait until every trial of a spec has finished (its result file exists), then exit 0; exit 1 on a timeout.

    D:\\Anaconda\\envs\\myo\\python.exe wait_batch.py <spec json> <timeout s>
"""
import json
import sys
import time
from pathlib import Path

spec = Path(sys.argv[1])
limit = float(sys.argv[2]) if len(sys.argv) > 2 else 1800.
names = [job["name"] for job in json.loads(spec.read_text(encoding="utf-8"))]
t0 = time.time()
while True:
    done = [n for n in names if (spec.parent / "runs" / n / "config.result.json").exists()]
    if len(done) == len(names):
        print("all %d trials finished in %.0f s" % (len(names), time.time() - t0))
        sys.exit(0)
    if time.time() - t0 > limit:
        print("timeout: %d of %d trials finished; missing %s" % (len(done), len(names), [n for n in names if n not in done]))
        sys.exit(1)
    time.sleep(10)
