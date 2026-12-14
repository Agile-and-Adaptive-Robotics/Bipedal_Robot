"""Does the draft's bibliography hold the keys Chapter 6 cites? Print any that are missing, and where Codex's bibliography has them.

    D:\\Anaconda\\python.exe bib_missing.py
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
MINE = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203")
CODEX = Path(r"C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec11_Dissertation\Source")
mine_bib = (MINE / "thesis.bib").read_bytes()
codex_bib = (CODEX / "thesis.bib").read_bytes()
keys = set()
for f in sorted((MINE / "chapters").glob("*.tex")) + [MINE / "main.tex"]:
    keys |= set(re.findall(r"\\cite[tp]?\{([^}]*)\}", f.read_text(encoding="utf-8")))
keys = {k.strip() for group in keys for k in group.split(",")}
have = set(re.findall(rb"@\w+\s*\{\s*([^,\s]+)\s*,", mine_bib))
codex_have = set(re.findall(rb"@\w+\s*\{\s*([^,\s]+)\s*,", codex_bib))
missing = sorted(k for k in keys if k.encode() not in have)
print(f"{len(keys)} citation keys in the draft; {len(missing)} missing from thesis.bib: {missing}")
for k in missing:
    if k.encode() in codex_have:
        i = codex_bib.find(k.encode())
        start = codex_bib.rfind(b"@", 0, i)
        end = codex_bib.find(b"\n@", i)
        print("Codex entry:\n" + codex_bib[start:end if end > 0 else None].decode("utf-8", errors="replace"))
    else:
        print(f"{k}: not in Codex's bibliography either")
