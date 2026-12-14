"""Wait until a search has produced its expected number of result lines, then exit 0.

    D:\\Anaconda\\envs\\myo\\python.exe wait_tune.py <result jsonl> <expected trials> <log> <timeout s> [stop file]

Also exits when the log reports a best trial (the search ran to its end), when the log shows a traceback, or when the
optional stop file exists (the escape watcher stopped the search). Exit 1 only on a timeout.
"""
import sys
import time
from pathlib import Path

result, expected, log = Path(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3])
limit = float(sys.argv[4]) if len(sys.argv) > 4 else 12000.
stop = Path(sys.argv[5]) if len(sys.argv) > 5 else None
t0 = time.time()


def count():
    try:
        return sum(1 for line in result.read_text(encoding="utf-8").splitlines() if line.strip())
    except OSError:
        return 0


def text():
    try:
        return log.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


while count() < expected and "BEST" not in text() and "Traceback" not in text() and not (stop and stop.exists()):
    if time.time() - t0 > limit:
        print(f"timeout: {count()} of {expected} result lines after {limit:.0f} s")
        sys.exit(1)
    time.sleep(20)
t = text()
print(f"{count()} of {expected} result lines after {time.time() - t0:.0f} s; ran to the end: {'BEST' in t}; traceback: {'Traceback' in t}; stop file: {bool(stop and stop.exists())}")
