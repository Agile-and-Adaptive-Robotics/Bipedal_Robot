"""Table 6.2: AnimatLab muscles are 'Linear Hill-type muscles' with the citation Ben supplied
(Deng et al. 2023, quoting Shadmehr's work). One bibliography entry is appended in binary mode.

    D:\\Anaconda\\python.exe -I patch_linear_hill.py [--dry]
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
DR = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203")
dry = "--dry" in sys.argv
bib = DR / "thesis.bib"
raw = bib.read_bytes()
text = raw.decode("utf-8", errors="replace")
for key in ("deng_biarticular_2023", "szczecinski_functional_2017"):
    i = text.find("{%s," % key)
    print(text[text.rfind("@", 0, i): text.find("\n@", i)][:600].replace("\r", ""))
    print("   ...")
if "shadmehr_mathematical_1992" in text:
    print("bibliography entry already present")
else:
    entry = ("\n\n@article{shadmehr_mathematical_1992,\n"
             "\tdoi = {10.1007/BF00204111},\n"
             "\ttitle = {A Mathematical Analysis of the Force-Stiffness Characteristics of Muscles in Control of a Single Joint System},\n"
             "\tjournal = {Biological Cybernetics},\n"
             "\tauthor = {Shadmehr, Reza and Arbib, Michael A.},\n"
             "\tyear = {1992},\n"
             "\tvolume = {66},\n"
             "\tnumber = {6},\n"
             "\tpages = {463--477},\n"
             "}\n")
    trailing_nl = raw.endswith(b"\n")
    data = entry.encode("utf-8") if trailing_nl else ("\n" + entry).encode("utf-8")
    if not dry:
        with bib.open("ab") as fh:
            fh.write(data)
        print("bibliography: appended shadmehr_mathematical_1992; earlier bytes unchanged:", bib.read_bytes()[:len(raw)] == raw)
    else:
        print("dry run: would append shadmehr_mathematical_1992")

F = DR / "chapters" / "60-sns.tex"
raw6 = F.read_bytes()
t = raw6.decode("utf-8").replace("\r\n", "\n")
pairs = [
    ("Li--Deng walker & Li--Deng circuit & Hill-type muscles in AnimatLab\\tnote{a} &",
     "Li--Deng walker & Li--Deng circuit & Linear Hill-type muscles in AnimatLab\\tnote{a} &"),
    ("\\item[a] Hill-type muscle as implemented in AnimatLab \\citep{cofer_animatlab_2010}.",
     "\\item[a] AnimatLab's linear Hill-type muscle model, from the work of Shadmehr \\citep{shadmehr_mathematical_1992,deng_biarticular_2023,cofer_animatlab_2010}."),
]
for old, new in pairs:
    assert t.count(old) == 1, (t.count(old), old[:60])
    t = t.replace(old, new)
if not dry:
    F.write_bytes((b"\xef\xbb\xbf" if raw6.startswith(b"\xef\xbb\xbf") else b"") + (t.replace("\n", "\r\n") if b"\r\n" in raw6 else t).encode("utf-8"))
print("Table 6.2: Li--Deng row and footnote a updated" + (" (dry run)" if dry else " WRITTEN"))
