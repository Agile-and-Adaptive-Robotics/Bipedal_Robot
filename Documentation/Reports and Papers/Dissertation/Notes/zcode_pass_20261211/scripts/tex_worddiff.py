"""Word-level changes between two versions of a LaTeX chapter, paragraph by paragraph.

    D:\\Anaconda\\python.exe tex_worddiff.py <old tex> <new tex> <output txt>

Pairs each changed paragraph of the old file with the most similar paragraph of the new file and prints only the words
that were removed (-) or added (+).
"""
import difflib
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
old, new, out = sys.argv[1:4]
A = Path(old).read_text(encoding="utf-8").splitlines()
B = Path(new).read_text(encoding="utf-8").splitlines()
sm = difflib.SequenceMatcher(None, A, B, autojunk=False)
lines = []
for tag, i1, i2, j1, j2 in sm.get_opcodes():
    if tag == "equal":
        continue
    if tag == "replace" and (i2 - i1) > 1 and (j2 - j1) > 1 and (i2 - i1) != (j2 - j1):
        # pair by best similarity
        used = set()
        for i in range(i1, i2):
            best, bj = 0., None
            for j in range(j1, j2):
                r = difflib.SequenceMatcher(None, A[i], B[j], autojunk=False).quick_ratio()
                if r > best:
                    best, bj = r, j
            if bj is not None:
                used.add(bj)
                wa, wb = A[i].split(), B[bj].split()
                d = [x for x in difflib.ndiff(wa, wb) if x[0] in "+-?"]
                lines.append(f"old L{i + 1} -> new L{bj + 1}: " + " ".join(d)[:1800])
        for j in range(j1, j2):
            if j not in used:
                lines.append(f"new L{j + 1} (no match in old): " + B[j][:1500])
        continue
    for i in range(i1, i2):
        lines.append(f"old L{i + 1} removed: " + A[i][:1500])
    for j in range(j1, j2):
        lines.append(f"new L{j + 1} added: " + B[j][:1500])
Path(out).write_text("\n".join(lines) + "\n", encoding="utf-8")
print(out, len(lines), "change records")
