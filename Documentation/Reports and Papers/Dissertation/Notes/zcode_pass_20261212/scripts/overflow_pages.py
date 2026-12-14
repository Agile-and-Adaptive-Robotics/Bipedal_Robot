"""List pages whose vector drawings or text run below the text block (possible oversized float).

    D:\\Anaconda\\python.exe -I -W ignore overflow_pages.py <main.pdf> [other.pdf ...]
"""
import sys

import fitz

for f in sys.argv[1:]:
    doc = fitz.open(f)
    bad = []
    for i in range(doc.page_count):
        page = doc[i]
        yb = 0.0
        for d in page.get_drawings():
            if d["rect"].y1 > yb and d["rect"].x0 > 60 and d["rect"].x1 < 560:
                yb = d["rect"].y1
        tb = 0.0
        for b in page.get_text("blocks"):
            x0, y0, x1, y1, tx = b[0], b[1], b[2], b[3], b[4]
            if y0 > 600 and len(tx.strip()) > 3 and not tx.strip().isdigit():
                tb = max(tb, y1)
        if yb > 690 or tb > 690:
            bad.append((i + 1, round(yb), round(tb)))
    print("%s: %d pages with content below 690 pt (page, lowest drawing, lowest text)" % (f[-40:], len(bad)))
    for p, yb, tb in bad[:20]:
        print("   page %d: drawing bottom %d, text bottom %d" % (p, yb, tb))
