"""Report numeric tokens that vanished or appeared between two versions of a chapter.

    D:\\Anaconda\\python.exe -I numcarry.py <before.tex> <after.tex>
"""
import re
import sys
from collections import Counter
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
NUM = re.compile(r"(?<![\w:])(?:\d[\d,]*\.?\d*|\.\d+)(?:e-?\d+)?")


def tokens(path):
    t = Path(path).read_bytes().decode("utf-8", errors="replace")
    t = re.sub(r"\\(?:label|ref|eqref|cite[pt]?)\{[^}]*\}", "", t)
    t = re.sub(r"\\includegraphics(?:\[[^\]]*\])?\{[^}]*\}", "", t)
    t = re.sub(r"\\begin\{[^}]*\}|\\end\{[^}]*\}", "", t)
    out = Counter()
    for m in NUM.finditer(t):
        s = m.group(0).replace(",", "")
        try:
            out[float(s)] += 1
        except ValueError:
            pass
    return out


a, b = tokens(sys.argv[1]), tokens(sys.argv[2])
lost = sorted(k for k in a if a[k] > b.get(k, 0))
new = sorted(k for k in b if b[k] > a.get(k, 0))
print("lost tokens (before count > after count):")
for k in lost:
    print("   %-g  before %d  after %d" % (k, a[k], b.get(k, 0)))
print("new tokens (after count > before count):")
for k in new:
    print("   %-g  after %d  before %d" % (k, b[k], a.get(k, 0)))
