"""Classify build folders: who made them (ZCode build script signature or folder name), whether they are inside the
repository and tracked by git, and whether they contain anything that is not a compiled output (read-only).

    D:\\Anaconda\\python.exe -I build_classify.py
"""
import datetime
import re
import subprocess
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
REPO = Path(r"D:\GitHub\Bipedal_Robot")
ROOTS = [Path(r"D:\temp"), REPO / "Documentation" / "Reports" / "Papers" / "Dissertation", REPO / "tmp"]
NAME = re.compile(r"^(build|output)[_a-zA-Z0-9.\-]*$", re.I)
DERIVED = {".aux", ".log", ".pdf", ".toc", ".lof", ".lot", ".out", ".bbl", ".blg", ".gz", ".fls", ".fdb_latexmk", ".bcf",
           ".run", ".xml", ".xdv", ".ind", ".nls", ".ilg", ".synctex", ".loc", ".dep", ".listing", ".lol", ".loi", ".loa", ".leo"}


def git_files():
    out = subprocess.run(["git", "-C", str(REPO), "-ls-files", "--", "tmp", "Documentation/Reports and Papers/Dissertation"],
                         capture_output=True).stdout.decode("utf-8", errors="replace")
    return set(l.strip().lower() for l in out.splitlines())


tracked = git_files()


def is_tracked(p):
    rel = str(p).replace("\\", "/").lower()
    if not rel.startswith(str(REPO).replace("\\", "/").lower() + "/"):
        return False
    r = rel[len(str(REPO)) + 1:]
    return any(f.startswith(r + "/") for f in tracked)


groups = {"A": [], "B": [], "C": []}
for root in ROOTS:
    if not root.exists():
        continue
    base = len(root.parts)
    limit = 3 if root.name == "temp" else 4
    for p in root.rglob("*"):
        try:
            if not p.is_dir() or p.name in {".git", "node_modules"} or len(p.parts) - base > limit:
                continue
            if not NAME.match(p.name) and not p.name.lower().startswith("build"):
                continue
            files = [f for f in p.rglob("*") if f.is_file()]
            if not any(f.name.lower() == "main.pdf" for f in files):
                continue
            status = p / "build_status.txt"
            zcode = ("\\zcode_" in str(p) or "/zcode_" in str(p).replace("\\", "/")
                     or (status.exists() and "passes run" in status.read_text(encoding="utf-8", errors="replace")))
            odd = [f for f in files if not (f.suffix.lower() in DERIVED or f.name.lower() in ("build_status.txt",) or re.match(r"pass\d+\.log", f.name, re.I))
                   and not (f.suffix.lower() == ".xml" and "mjc" in str(f).lower())]
            size = sum(f.stat().st_size for f in files)
            tr = is_tracked(p)
            rec = (size, datetime.datetime.fromtimestamp(p.stat().st_mtime).strftime("%m-%d"), tr, p, len(files), odd)
            if zcode and not odd:
                groups["A"].append(rec)
            elif zcode:
                groups["B"].append(rec)
            else:
                groups["C"].append(rec)
        except (PermissionError, OSError):
            continue
for g, title in (("A", "ZCode builds, compiled outputs only (delete candidates)"),
                 ("B", "ZCode builds that hold other files (look before deleting)"),
                 ("C", "Not made by ZCode (Ben's call)")):
    rows = groups[g]
    print("\n=== %s: %s | %d folders, %.0f MB" % (g, title, len(rows), sum(r[0] for r in rows) / 1e6))
    by = {}
    for r in rows:
        by.setdefault(str(r[3]).rsplit("\\", 1)[0] if not re.search(r"\\build[^\\]*$", str(r[3]), re.I) else str(r[3]).rsplit("\\", 1)[0], []).append(r)
    for parent, rs in sorted(by.items(), key=lambda kv: kv[0].lower()):
        names = ", ".join("%s(%.0f MB%s)" % (r[3].name, r[0] / 1e6, ", tracked" if r[2] else "") for r in rs)
        print("  %-92s %s" % (parent[:92], names[:150]))
        if g == "B":
            for r in rs:
                print("        other files:", [str(f.relative_to(r[3]))[:60] for f in r[5][:6]])
