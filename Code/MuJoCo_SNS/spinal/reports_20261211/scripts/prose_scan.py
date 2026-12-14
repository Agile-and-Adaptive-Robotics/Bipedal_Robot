"""Prose paragraphs of a LaTeX chapter with line numbers, plus a scan for flagged words.

    D:\Anaconda\envs\myo\python.exe prose_scan.py <tex> [--scan | --slice a b]
"""
import re
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
lines = open(sys.argv[1], encoding="utf8").read().split("\n")
FLAG = {"sleeve": "banned word", "plant": "model, not plant", "basin": "perturbation trials", "hold-out": "validation/training", "holdout": "validation/training",
        "Hunt-l": "Hunt-lineage", "Hunt model": "Hunt model", "silent route": "not accepted", "MOUNT": "not accepted", "mounting": "not accepted",
        "campaign": "provenance in prose", "wean": "check wording", "2026": "date in prose", "2025": "date in prose", "stepping in place": "check", "walks": "claim", "walking": "claim",
        "real time": "scoped claim", "plantar": "anatomy, fine"}


def is_prose(i, s):
    t = s.strip()
    return len(t) > 160 and not t.startswith(("\\", "%", "&", "|")) and "\caption" not in t[:40] and "&" not in t[:200]


prose = [(i + 1, s) for i, s in enumerate(lines) if is_prose(i, s)]
print(f"{len(lines)} lines; {len(prose)} prose paragraphs; {sum(len(s) for _, s in prose)} characters of prose")
if "--scan" in sys.argv:
    for i, s in enumerate(lines, 1):
        for w, why in FLAG.items():
            for m in re.finditer(re.escape(w), s):
                a = max(0, m.start() - 70); print(f"{i:4d} [{why}] ...{s[a:m.end() + 90]}...")
    print("--- paragraphs with fewer than three sentences (rough count)")
    for i, s in prose:
        n = len(re.findall(r"[.!?](?:\s|\|$)", re.sub(r"(?:etc|e\.g|i\.e|Fig|vs|approx|Eq|No|No|cf|Sec|Tab)\.", "", s)))
        if n < 3:
            print(f"{i:4d} sentences~{n}: {s[:150]}")
    print("--- em-dashes (---) in prose:", sum(s.count("---") for _, s in prose))
if "--slice" in sys.argv:
    a = int(sys.argv[sys.argv.index("--slice") + 1]); b = int(sys.argv[sys.argv.index("--slice") + 2])
    for i, s in prose:
        if a <= i < b:
            print(f"\n[{i}] {s}")
