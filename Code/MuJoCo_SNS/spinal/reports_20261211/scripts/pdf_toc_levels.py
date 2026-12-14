"""Bookmarks of a PDF with their levels, from the first entry whose title contains a start phrase to the last.

    D:/Anaconda/python.exe -I pdf_toc_levels.py <pdf> <start phrase> [output file]
"""
import sys
import pymupdf

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
doc = pymupdf.open(sys.argv[1])
toc = doc.get_toc()
first = next((i for i, t in enumerate(toc) if sys.argv[2].lower() in t[1].lower()), 0)
lines = [f"{Path(sys.argv[1]).name}: {len(doc)} pages, {len(toc)} bookmarks, printed from {first}" for Path in [__import__('pathlib').Path]]
lines += ["  " * (t[0] - 1) + f"{t[1]} .... {t[2]}" for t in toc[first:]]
text = "\n".join(lines)
if len(sys.argv) > 3:
    open(sys.argv[3], "w", encoding="utf-8").write(text)
print(text)
