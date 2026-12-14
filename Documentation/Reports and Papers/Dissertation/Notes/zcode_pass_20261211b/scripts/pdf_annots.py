"""List annotations (highlights, text boxes, notes, and others) in a PDF. Read-only: the file is opened, never written.

    D:\\Anaconda\\python.exe -I pdf_annots.py <pdf> [chapter title text]
"""
import datetime
import sys
from pathlib import Path

import pymupdf

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
path = Path(sys.argv[1])
needle = sys.argv[2] if len(sys.argv) > 2 else "Tools for Constructing and Testing Neuromechanical Models"
st = path.stat()
print("file:", path)
print("size %d bytes | modified %s" % (st.st_size, datetime.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M:%S")))
try:
    with path.open("r+b"):
        pass
    print("lock: not open for writing by another program")
except PermissionError:
    print("lock: open in another program (a viewer may still hold unsaved annotations)")
doc = pymupdf.open(str(path))
print("pages:", len(doc), "| metadata modificationDate:", doc.metadata.get("modDate"))
ch = [i + 1 for i, p in enumerate(doc) if p.search_for(needle)]
print("chapter heading found on PDF pages:", ch[:4], "| labels:", [doc[i - 1].get_label() for i in ch[:4]])
total = 0
kinds = {}
for i, page in enumerate(doc):
    annot = page.first_annot
    while annot:
        total += 1
        name = annot.type[1] if isinstance(annot.type, (tuple, list)) else str(annot.type)
        kinds[name] = kinds.get(name, 0) + 1
        info = annot.info or {}
        r = annot.rect
        line = "PDF p.%d (label %s) | %-14s | at y=%.0f x=%.0f" % (i + 1, page.get_label(), name, r.y0, r.x0)
        print("\n" + line)
        marked = ""
        try:
            verts = annot.vertices
            if verts and name in ("Highlight", "Underline", "StrikeOut", "Squiggly"):
                parts = []
                for k in range(0, len(verts) - 3, 4):
                    q = pymupdf.Quad(verts[k:k + 4]).rect
                    parts.append(page.get_textbox(q).strip())
                marked = " ".join(parts)
        except Exception as e:  # noqa
            marked = "(could not read marked text: %s)" % e
        if marked:
            print("   marked text: %s" % marked[:700])
        content = (info.get("content") or "").strip()
        if content:
            print("   text: %s" % content[:1500].replace("\n", " / "))
        if info.get("title"):
            print("   author: %s" % info.get("title"))
        if info.get("subject"):
            print("   subject: %s" % info.get("subject"))
        if not marked and not content:
            clip = pymupdf.Rect(50, max(0, r.y0 - 4), page.rect.width - 50, min(page.rect.height, r.y1 + 16))
            print("   text under the annotation: %s" % page.get_textbox(clip).strip()[:400])
        annot = annot.next
print("\nannotations found:", total, kinds or "")
