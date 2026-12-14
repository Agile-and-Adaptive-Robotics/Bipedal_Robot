"""Check that the last data row of each table sits on the same page as its caption.

    D:\\Anaconda\\python.exe -I -W ignore pdf_tables2.py <main.pdf> <chapter.tex> <chapter.aux> [label ...]

Number and page come from the chapter aux file. The caption page is located in
the PDF by the caption string "Table <number>"; the last row is taken from the
chapter source and its distinctive tokens must appear on that same page after
whitespace, hyphens and punctuation are removed.
"""
import re
import sys
from pathlib import Path

import fitz

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
pdf, tex, aux = sys.argv[1:4]
want = set(sys.argv[4:])
doc = fitz.open(pdf)
t = Path(tex).read_bytes().decode("utf-8", errors="replace")
a = Path(aux).read_bytes().decode("utf-8", errors="replace")


def squeeze(s):
    return re.sub(r"[^0-9a-zA-Z]+", "", s)


def cell_tokens(cell):
    c = cell
    for _ in range(3):
        c = re.sub(r"\\(?:qty|SI)\{([^{}]*)\}\{[^{}]*\}", r"\1", c)
        c = re.sub(r"\\(?:num|textbf|textit|emph|mbox|mathrm|text)\{([^{}]*)\}", r"\1", c)
        c = re.sub(r"\\multirow\{[^{}]*\}\{[^{}]*\}\{([^{}]*)\}", r"\1", c)
    c = re.sub(r"\\(?:unit|cite[pt]?|ref|label)\{[^{}]*\}", " ", c)
    toks = re.findall(r"[A-Za-z][A-Za-z\-]{3,}|\d+\.\d+|\d+", c)
    return [x for x in toks if "\\" not in x and x.lower() not in ("tabular", "multicolumn", "raggedright", "arraybackslash", "textwidth", "hsize", "linewidth")]


raw = [re.sub(r"\s+", " ", doc[i].get_text()) for i in range(doc.page_count)]
pages = [squeeze(p) for p in raw]
bad = 0
n = 0
for m in re.finditer(r"\\begin\{(table\*?|sidewaystable)\}.*?\\end\{\1\}", t, flags=re.S):
    blk = m.group(0)
    lm = re.search(r"\\label\{(tab:[^}]+)\}", blk)
    if not lm:
        continue
    label = lm.group(1)
    if want and label not in want:
        continue
    am = re.search(r"\\newlabel\{" + re.escape(label) + r"\}\{\{([^}]*)\}\{(\d+)\}", a)
    if not am:
        print("%-28s NOT IN AUX" % label)
        bad += 1
        continue
    num, page = am.group(1), int(am.group(2))
    body = blk[blk.rfind(r"\begin{tabular"):]
    rows = [r.strip()[:-2] for r in body.splitlines() if r.strip().endswith(r"\\") and "&" in r]
    if not rows:
        print("%-28s no rows found" % label)
        bad += 1
        continue
    toks = []
    for c in rows[-1].split("&"):
        toks += cell_tokens(c)
    toks = toks[:8] or [squeeze(rows[-1].split("&")[-1])]
    pat = re.compile(r"Table\s+" + re.escape(num) + r"\s*:")
    cap = [i + 1 for i, p in enumerate(raw) if i > 12 and pat.search(p)]
    hit = [i + 1 for i, p in enumerate(pages) if all(squeeze(x) in p for x in toks)]
    ok = bool(set(cap) & set(hit))
    n += 1
    bad += 0 if ok else 1
    print("%-28s %-4s aux p%-4d caption %s  last row %s  %s  [%s]" % (
        label, num, page, cap[:5], hit[:5], "OK" if ok else "CHECK", " ".join(toks)[:60]))
print("tables checked: %d   needing a look: %d" % (n, bad))
