"""List build folders and build by-products with size and date (read-only).

    D:\\Anaconda\\python.exe -I build_audit.py
"""
import datetime
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
ROOTS = [Path(r"D:\temp"), Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation"),
         Path(r"D:\GitHub\Bipedal_Robot\tmp")]
NAME = __import__("re").compile(r"^(build|output|pages_|preview)[_a-zA-Z0-9.\-]*$", __import__("re").I)


def size(p):
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file())


rows = []
for root in ROOTS:
    if not root.exists():
        print("missing root:", root)
        continue
    depth_limit = 3 if root.name == "temp" else 4
    base_depth = len(root.parts)
    for p in root.rglob("*"):
        try:
            if not p.is_dir() or p.name in {".git", "node_modules"}:
                continue
            if len(p.parts) - base_depth > depth_limit:
                continue
            if NAME.match(p.name) and (("main.pdf" in [f.name for f in p.iterdir() if f.is_file()]) or p.name.lower().startswith("build") or p.name.startswith("pages_")):
                rows.append((p, size(p), datetime.datetime.fromtimestamp(p.stat().st_mtime)))
        except (PermissionError, OSError):
            continue
rows.sort(key=lambda r: str(r[0]).lower())
tot = 0
for p, s, d in rows:
    tot += s
    print("%8.1f MB  %s  %s" % (s / 1e6, d.strftime("%Y-%m-%d %H:%M"), p))
print("TOTAL %.1f MB in %d folders" % (tot / 1e6, len(rows)))
print("\ntop-level entries of D:\\temp\\zcode_pass_* :")
for d in sorted(Path(r"D:\temp").glob("zcode_pass_*")):
    print(" ", d.name)
    for f in sorted(d.iterdir()):
        print("      %-34s %s" % (f.name, ("%.1f MB" % (size(f) / 1e6)) if f.is_dir() else "%.1f KB" % (f.stat().st_size / 1e3)))
