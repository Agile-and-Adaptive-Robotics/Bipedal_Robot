"""Scan the combined Chapter 6 for Ben's wording rules; print each hit with its line.

    D:\\Anaconda\\python.exe ch6_scan.py
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\60-sns.tex")
RULES = [
    ("banned or flagged words", r"(?i)\b(sleeve|basin|hold[- ]?out|held[- ]?out|Hunt[- ]lineage|Hunt model|silent routes|mounting|selected|selects|delve|crucial|moreover|furthermore|robust|seamless|plant|plants|landed|landing|validation set|training set)\b"),
    ("first person plural", r"\b(we|our|us|let's)\b"),
    ("dashes, symbols, dates", r"(---|–|—|®|™|\b20\d\d\b|\bJanuary\b|\bFebruary\b|\bMarch\b|\bApril\b|\bMay\b|\bJune\b|\bJuly\b|\bAugust\b|\bSeptember\b|\bOctober\b|\bNovember\b|\bDecember\b|campaign)"),
    ("comments in the source", r"(?<!\\)%"),
    ("unexpanded units or bare numbers with units", r"\b\d+\s?(N·m|N m|mm|m/s|ms|kHz|Hz)\b(?![\w$])"),
]
lines = P.read_text(encoding="utf-8").splitlines()
for title, pat in RULES:
    hits = [(i + 1, m.group(0)) for i, ln in enumerate(lines) for m in re.finditer(pat, ln)]
    print(f"\n{title}: {len(hits)} hits")
    for i, w in hits[:60]:
        ln = lines[i - 1]
        k = ln.find(w)
        print(f"  L{i}: ...{ln[max(0, k - 70):k + 70]}...")
print(f"\n{len(lines)} lines; paragraphs (non-table, non-figure) with fewer than three sentences:")
for i, ln in enumerate(lines):
    s = ln.strip()
    if not s or s.startswith(("\\", "%", "&")) or "&" in s or s.endswith("\\\\"):
        continue
    n = len(re.findall(r"[.?!](?=\s+[A-Z\\]|\s*$)", s))
    if n < 3:
        print(f"  L{i + 1} ({n} sentences, {len(s)} chars): {s[:110]}")
