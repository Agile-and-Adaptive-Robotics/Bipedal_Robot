"""Print Codex Y7's Results 6.3.1 block and check the figures and labels it uses against the working copy (read-only).

    D:\\Anaconda\\python.exe -I y7_check.py
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
Y7 = Path(r"C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec11_Dissertation_Y7\Source")
DISS = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation")
WORK = DISS / "Draft_ZCode_20261203" / "chapters"
FIG = DISS / "Figures"

ch6 = (Y7 / "chapters" / "60-sns.tex").read_text(encoding="utf-8")
appd = (Y7 / "chapters" / "95-AppendixD.tex").read_text(encoding="utf-8")


def between(text, start, end):
    assert text.count(start) == 1, (start, text.count(start))
    i = text.index(start)
    j = text.index(end, i)
    return text[i:j]


blk61 = between(ch6, r"\subsection{Stage 4 on the BiW2Lvar+ Human Model}", r"\subsection{Stage 4 on the CAD Robot}")
print("=== Y7 6.3.1 block, %d chars, %d lines" % (len(blk61), blk61.count("\n")))
for n, line in enumerate(blk61.split("\n"), 1):
    if line.strip():
        print("%3d| %s" % (n, line))

blocks = {"6.3.1": blk61,
          "appd": between(appd, r"\subsection{Physical Tests by Mechanical Model and Controller}",
                          r"\subsection{BiW2Lvar+ Coordination with the Feet Off the Ground}")}
labels_work = set()
for f in WORK.glob("*.tex"):
    labels_work |= set(re.findall(r"\\label\{([^}]+)\}", f.read_text(encoding="utf-8")))
figs_work = {p.name for d in (FIG / "60-sns", FIG / "95-AppendixD", DISS / "Draft_ZCode_20261203" / "figs" / "60-sns",
                              DISS / "Draft_ZCode_20261203" / "figs" / "95-AppendixD") if d.exists() for p in d.iterdir()}
flagged = re.compile(r"\b(selected|select|checks?|checked|checking|hold[- ]?outs?|landing|landed|plants?|we|our|ours|us)\b", re.I)
for name, blk in blocks.items():
    print("\n=== checks for block", name)
    for lab in sorted(set(re.findall(r"\\ref\{([^}]+)\}", blk))):
        if lab not in labels_work and ("\\label{%s}" % lab) not in blk:
            print("   MISSING label in working copy:", lab)
    for g in sorted(set(re.findall(r"\\includegraphics\[[^\]]*\]\{([^}]+)\}", blk))):
        print("   figure", g, "exists in working Figures:", g in figs_work)
    for m in flagged.finditer(blk):
        ctx = blk[max(0, m.start() - 50): m.end() + 50].replace("\n", " ")
        print("   flagged word %r: ...%s..." % (m.group(0), ctx))
    print("   new labels defined in block:", sorted(set(re.findall(r"\\label\{([^}]+)\}", blk))))
    print("   includegraphics in block:", len(re.findall(r"\\includegraphics", blk)))
