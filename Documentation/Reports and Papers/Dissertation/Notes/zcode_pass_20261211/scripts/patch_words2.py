"""One remaining author-voice fix on Chapter 7 line 21.

    D:\Anaconda\python.exe patch_words2.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
p = Path(r"D:\GitHub\Ben Bolen") if False else Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\70-overall.tex")
s = p.read_text(encoding="utf-8")
old = "We used this measured dependence on resting length"
assert s.count(old) == 1, s.count(old)
p.write_text(s.replace(old, "I used this measured dependence on resting length"), encoding="utf-8")
print("fixed")
