"""Flagged words in files touched in this pass: one-word substitutions under Ben's standing word rules.

    D:\\Anaconda\\python.exe patch_words.py

"selected" -> optimized / chosen where that is the meaning; "we"/"our" -> I / the for Ben's own work.
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
CH = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters")
PAIRS = {
    "70-overall.tex": [
        ("On our isometric test jig,", "On the isometric test jig,"),
        ("within the range we tested.", "within the tested range."),
        ("In our earlier evaluation,", "In an earlier evaluation,"),
        ("testing the selected settings against", "testing the optimized settings against"),
        ("required by the selected controller", "required by the chosen controller"),
    ],
    "95-AppendixD.tex": [
        ("For our course project, Morrow and I used", "For a course project, Morrow and I used"),
    ],
    "02-abstract.tex": [
        ("to exceed selected human-muscle reference torques", "to exceed chosen human-muscle reference torques"),
    ],
}
for name, pairs in PAIRS.items():
    p = CH / name
    s = p.read_text(encoding="utf-8")
    for old, new in pairs:
        assert s.count(old) == 1, (name, s.count(old), old)
        s = s.replace(old, new)
    p.write_text(s, encoding="utf-8")
    print(name, len(pairs), "substitutions")
s = (CH / "70-overall.tex").read_text(encoding="utf-8").split("\n")[20]
i = s.find("We used")
print("remaining 'We used' on line 21:", repr(s[max(0, i - 80):i + 200]) if i >= 0 else None)
