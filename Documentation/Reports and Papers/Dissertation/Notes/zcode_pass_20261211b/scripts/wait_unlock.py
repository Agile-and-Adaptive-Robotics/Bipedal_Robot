"""Wait until the root dissertation PDF is no longer locked by another program.

    D:\\Anaconda\\python.exe -I wait_unlock.py [max seconds]
Exit code 0 when the file can be opened for writing, 1 on timeout.
"""
import sys
import time
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
target = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Bolen_Dissertation.pdf")
limit = int(sys.argv[1]) if len(sys.argv) > 1 else 900
t0 = time.time()
while time.time() - t0 < limit:
    try:
        with target.open("r+b"):
            pass
        print("UNLOCKED after %d s" % (time.time() - t0))
        sys.exit(0)
    except PermissionError:
        time.sleep(3)
print("STILL LOCKED after %d s" % limit)
sys.exit(1)
