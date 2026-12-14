"""Pages of the new figures from the chapter aux, printed size vs source size, and a contact sheet.

    D:\\Anaconda\\python.exe -I -W ignore newfig_pages.py <build folder> <out png>
"""
import re
import sys
from pathlib import Path

import fitz

B = Path(sys.argv[1])
a = (B / "chapters" / "97-AppendixF.aux").read_bytes().decode("utf-8", errors="replace")
doc = fitz.open(str(B / "main.pdf"))
FIG = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Figures\97-AppendixF")
names = ["app_layer_deletion_traces", "app_model_kinematic_overlay", "app_curriculum_traces", "app_w2l_intervention_traces", "app_cad_traces"]
raw = [doc[i].get_text() for i in range(doc.page_count)]
pages = []
for n in names:
    m = re.search(r"\\newlabel\{(fig:[^}]*%s[^}]*)\}\{\{([^}]*)\}\{(\d+)\}" % n.split("_", 1)[1][:14], a)
    lab, num, pg = m.group(1), m.group(2), int(m.group(3))
    hits = [i for i, tx in enumerate(raw) if re.search(r"Figure\s+%s\s*:" % re.escape(num), tx)]
    src = fitz.open(str(FIG / (n + ".pdf")))[0].rect
    for h in hits:
        xs0, ys0, xs1, ys1 = [], [], [], []
        for d in doc[h].get_drawings():
            r = d["rect"]
            xs0.append(r.x0); ys0.append(r.y0); xs1.append(r.x1); ys1.append(r.y1)
        w = max(xs1) - min(xs0); hh = max(ys1) - min(ys0)
        print("%-32s %s page %d | source %.2f x %.2f in | printed %.2f x %.2f in | scale %.3f | figure top %.0f bottom %.0f pt (page 792)" % (
            n, lab, h + 1, src.width / 72, src.height / 72, w / 72, hh / 72, w / src.width, min(ys0), max(ys1)))
        pages.append(h)
    print("    text mentions:", len([i for i, tx in enumerate(raw) if re.search(r"Figure\s+%s(?![\d.])" % re.escape(num), tx)]))
zoom, cols = 0.55, 3
pix = [fitz.Pixmap(doc[p].get_pixmap(matrix=fitz.Matrix(zoom, zoom), alpha=False)) for p in pages]
w, h = pix[0].width, pix[0].height
rows = (len(pix) + cols - 1) // cols
sheet = fitz.open()
for _ in range(1):
    pass
import numpy as np
canvas = np.full((rows * h, cols * w, 3), 255, dtype=np.uint8)
for k, px in enumerate(pix):
    arr = np.frombuffer(px.samples, dtype=np.uint8).reshape(px.height, px.width, px.n)[:, :, :3]
    r, c = divmod(k, cols)
    canvas[r * h:(r + 1) * h, c * w:(c + 1) * w] = arr
out = fitz.Pixmap(fitz.csRGB, canvas.shape[1], canvas.shape[0], canvas.tobytes(), False)
out.save(sys.argv[2])
print("sheet saved", sys.argv[2], out.width, out.height)
