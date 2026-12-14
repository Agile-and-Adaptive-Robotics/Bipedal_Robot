"""Locate key pages of a build and render them for inspection.

    D:\\Anaconda\\python.exe -I inspect_pages.py <build folder> <out folder> [page,label ...]
"""
import sys
from pathlib import Path

import pymupdf

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
build, out = Path(sys.argv[1]), Path(sys.argv[2])
doc = pymupdf.open(str(build / "main.pdf"))
print("pages:", len(doc))
needles = {
    "tab61": "Tools I developed or adapted",
    "tab62": "Mechanical model families, the synthetic nervous system",
    "tab63": "The five stages used to evaluate a controller",
    "subsub": "Preparing the Mechanical Models",
    "compliant": "Compliant-Tendon Muscle Model",
    "snssim": "SNS-Simscape Blocks, Signals, and the MuJoCo",
    "harness": "Virtual Harness and Support",
    "lumbar": "Recruitment of the Lumbar Muscles by the Leg Rhythms",
    "robot372": "Pressure-Driven robot2372 and the Survey Baseline",
}
found = {}
for key, s in needles.items():
    hits = [i + 1 for i, p in enumerate(doc) if p.search_for(s)]
    found[key] = hits
    print("%-9s %-62s pages %s" % (key, s[:62], hits[:6]))
toc = [i + 1 for i, p in enumerate(doc) if "Contents" in p.get_text()[:200]]
lot = [i + 1 for i, p in enumerate(doc) if "List of Tables" in p.get_text()[:200]]
lof = [i + 1 for i, p in enumerate(doc) if "List of Figures" in p.get_text()[:200]]
print("Contents starts", toc[:2], "| List of Tables", lot[:2], "| List of Figures", lof[:2])
for key in ("6.2.1.1", "6.2.3.1", "D.1.2.1", "D.1.4.5", "6.3.1", "D.3.3"):
    pages = [i + 1 for i, p in enumerate(doc) if [l for l in p.get_text().splitlines() if l.strip() == key]]
    print("number %s printed alone on pages %s" % (key, pages[:5]))
out.mkdir(parents=True, exist_ok=True)
want = []
for k in ("tab61", "tab62", "tab63", "subsub", "harness", "lumbar"):
    if found[k]:
        want.append(found[k][0])
want += (toc[:1] or []) + (lot[:1] or [])
want = sorted(set(want))
print("rendering pages:", want)
for n in want:
    p = doc[n - 1]
    r = p.rect
    dpi = 62 if r.width > r.height else 80
    p.get_pixmap(dpi=dpi).save(str(out / ("p%03d.png" % n)))
print("landscape pages among them:", [n for n in want if doc[n - 1].rect.width > doc[n - 1].rect.height])
