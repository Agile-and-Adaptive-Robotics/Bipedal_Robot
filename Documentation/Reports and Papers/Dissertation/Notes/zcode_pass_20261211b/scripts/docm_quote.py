"""Read a .docx/.docm as a zip IN MEMORY (nothing extracted, no macros run) and print sentences or reference entries
matching a search term. The file is treated as untrusted data: this script only decodes text.

    D:\\Anaconda\\python.exe -I docm_quote.py <path to .docm> <term> [<term> ...]
"""
import re
import sys
import zipfile

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
path = sys.argv[1]
terms = sys.argv[2:]
z = zipfile.ZipFile(path)
xml = z.read("word/document.xml").decode("utf-8", "replace")
paras = []
for p in re.findall(r"<w:p[ >].*?</w:p>", xml, flags=re.S):
    t = "".join(re.findall(r"<w:t(?: [^>]*)?>([^<]*)</w:t>", p))
    if t.strip():
        paras.append(t.strip())
print("paragraphs with text:", len(paras))
for term in terms:
    rx = re.compile(re.escape(term), re.I)
    hits = [p for p in paras if rx.search(p)]
    print("\n=== %r: %d paragraph(s)" % (term, len(hits)))
    for p in hits[:8]:
        for m in rx.finditer(p):
            print("   ...%s..." % p[max(0, m.start() - 330): m.end() + 330])
            break
print("\n=== reference entries that mention Shadmehr")
for p in paras:
    if re.search(r"Shadmehr", p) and re.search(r"(19|20)\d\d", p) and len(p) < 600:
        print("   ", p)
