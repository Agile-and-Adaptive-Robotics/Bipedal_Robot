"""Deliver the built dissertation: root PDF and a source ZIP; superseded deliveries move to Archive with a date.

    D:\\Anaconda\\python.exe deliver.py <build folder name>
"""
import datetime
import shutil
import sys
import zipfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
D = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation")
DR = D / "Draft_ZCode_20261203"
build = DR / sys.argv[1]
pdf, zipped = D / "Bolen_Dissertation.pdf", D / "Bolen_Dissertation.zip"
# Every delivery moves the files it replaces into a new dated folder, so no delivered version is overwritten.
arc = D / "Archive" / ("delivery_before_" + datetime.datetime.now().strftime("%Y%m%d_%H%M"))
arc.mkdir(parents=True, exist_ok=True)
for f in (pdf, zipped):
    if f.exists() and not (arc / f.name).exists():
        shutil.move(str(f), str(arc / f.name))
shutil.copyfile(build / "main.pdf", pdf)
count = 0
with zipfile.ZipFile(zipped, "w", zipfile.ZIP_DEFLATED) as z:
    for f in sorted(DR.rglob("*")):
        rel = f.relative_to(DR)
        if not f.is_file() or rel.parts[0].startswith("build") or rel.parts[0] in ("preview", "__pycache__") or f.suffix in (".log", ".aux") or f.name.startswith("FSA_tab") or f.name.startswith("build"):
            continue
        z.write(f, Path("Bolen_Dissertation") / rel)
        count += 1
    z.write(pdf, Path("Bolen_Dissertation") / "Bolen_Dissertation.pdf")
print("delivered:", pdf, round(pdf.stat().st_size / 1e6, 1), "MB |", zipped, round(zipped.stat().st_size / 1e6, 1), "MB,", count + 1, "files | previous delivery kept in", arc)
