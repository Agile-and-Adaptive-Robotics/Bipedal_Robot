"""Rebuild the delivered source ZIP so it extracts as a self-contained folder that builds.

    D:\\Anaconda\\python.exe deliver_zip.py
"""
import sys
import zipfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
D = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation")
DR = D / "Draft_ZCode_20261203"
zipped = D / "Bolen_Dissertation.zip"
n_src = n_fig = 0
with zipfile.ZipFile(zipped, "w", zipfile.ZIP_DEFLATED) as z:
    for f in sorted(DR.rglob("*")):
        rel = f.relative_to(DR)
        if not f.is_file() or rel.parts[0].startswith("build") or rel.parts[0] in ("preview", "__pycache__", "Figures") or f.suffix in (".log", ".aux") or f.name.startswith("FSA_tab"):
            continue
        z.write(f, Path("Bolen_Dissertation") / "Draft_ZCode_20261203" / rel)
        n_src += 1
    for f in sorted((D / "Figures").rglob("*")):
        if not f.is_file() or set(f.relative_to(D / "Figures").parts) & {"Deprecated", "components", "Components"}:
            continue
        z.write(f, Path("Bolen_Dissertation") / "Figures" / f.relative_to(D / "Figures"))
        n_fig += 1
    z.write(D / "Bolen_Dissertation.pdf", Path("Bolen_Dissertation") / "Bolen_Dissertation.pdf")
print(zipped, round(zipped.stat().st_size / 1e6, 1), "MB | source files", n_src, "| figure files", n_fig)
