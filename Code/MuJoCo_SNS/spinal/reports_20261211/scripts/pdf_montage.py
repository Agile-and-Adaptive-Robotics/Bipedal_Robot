"""Render pages of the built PDF into a montage for a visual check.

    D:\\Anaconda\\python.exe pdf_montage.py <pdf> <output png> <dpi> <page> [<page> ...]
"""
import sys
from pathlib import Path

import pymupdf
from PIL import Image

pdf, out, dpi = sys.argv[1], sys.argv[2], int(sys.argv[3])
pages = [int(x) for x in sys.argv[4:]]
doc = pymupdf.open(pdf)
ims = []
for p in pages:
    pix = doc[p - 1].get_pixmap(dpi=dpi)
    ims.append(Image.frombytes("RGB", (pix.width, pix.height), pix.samples))
w, h = ims[0].size
cols = 2 if len(ims) > 1 else 1
rows = (len(ims) + cols - 1) // cols
sheet = Image.new("RGB", (cols * w + (cols - 1) * 8, rows * h + (rows - 1) * 8), "gray")
for i, im in enumerate(ims):
    sheet.paste(im, ((i % cols) * (w + 8), (i // cols) * (h + 8)))
sheet.save(out)
print(out, sheet.size, "pages", pages)
