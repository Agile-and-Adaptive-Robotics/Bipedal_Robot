"""Section headings and page numbers of a dissertation PDF, from its table of contents.

    D:\\Anaconda\\python.exe -I pdf_toc.py <pdf> [chapter number] [output text file]

Prints the page count and every contents line (number, title, page). With a chapter number it keeps that chapter and the
appendices. Contents lines are read from the bookmarks when the PDF has them, otherwise from the pages that carry
"Contents" in their first lines.
"""
import re
import sys
from pathlib import Path

import fitz

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
doc = fitz.open(sys.argv[1])
chapter = sys.argv[2] if len(sys.argv) > 2 else None
lines = []
toc = doc.get_toc()
if toc:
    lines = [f"{t[1]}  ....  {t[2]}" for t in toc]
else:
    for page in doc:
        text = page.get_text()
        if "Contents" in text[:200]:
            for raw in text.splitlines():
                m = re.match(r"^((?:\d+(?:\.\d+)*|[A-Z](?:\.\d+)*)(?:\.\d+)?)\s+(.+?)\s+(\d+)\s*$", raw.strip())
                if m:
                    lines.append(f"{m.group(1)} {m.group(2)} .... {m.group(3)}")
if chapter is not None:
    keep = []
    for x in lines:
        num = x.split()[0]
        if num.startswith(chapter + ".") or num.startswith(chapter + " ") or num == chapter or re.match(r"^[A-Z](\.\d+)?$", num):
            keep.append(x)
    lines = keep
out = [f"{Path(sys.argv[1]).name}: {len(doc)} pages, {len(lines)} headings kept"]
out += lines
text = "\n".join(out)
if len(sys.argv) > 3:
    Path(sys.argv[3]).write_text(text, encoding="utf-8")
print(text)
