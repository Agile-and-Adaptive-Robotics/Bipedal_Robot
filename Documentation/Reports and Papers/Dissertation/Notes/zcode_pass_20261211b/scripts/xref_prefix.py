"""Make cross-reference words match their targets.

A section-level label inside an appendix is referred to as 'Section D.x', an appendix as 'Appendix X', and a main
chapter as 'Chapter N'. Groups that contain a float, an equation, or an unclassified label are left alone and listed.
The protected muscles chapter (20-muscles.tex) is never edited; its hits are reported.

    D:\\Anaconda\\python.exe -I xref_prefix.py [--dry]
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
CH = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters")
dry = "--dry" in sys.argv
PROTECTED = "20-muscles.tex"
files = sorted(CH.glob("*.tex"))
raw = {f.name: f.read_bytes() for f in files}
text = {n: b.decode("utf-8-sig").replace("\r\n", "\n") for n, b in raw.items()}
appendix = {n: bool(re.search(r"\\chapter\{Appendix", t)) for n, t in text.items()}

HEAD = re.compile(r"\\(chapter|section|subsection|subsubsection)\*?\{")
FLOAT = re.compile(r"\\begin\{((?:table|figure|sidewaystable|longtable|tabular)\*?)\}")
FEND = re.compile(r"\\end\{((?:table|figure|sidewaystable|longtable|tabular)\*?)\}")
kind, where = {}, {}
for n, t in text.items():
    stack, last_head, pend, eq = [], None, False, 0
    for line in t.split("\n"):
        h = HEAD.search(line)
        labels = re.findall(r"\\label\{([^}]+)\}", line)
        k = None
        if labels:
            if h:
                k = h.group(1)
            elif pend and not stack:
                k = last_head
            elif stack:
                k = "float:" + stack[-1]
            elif eq:
                k = "equation"
            for lab in labels:
                kind.setdefault(lab, k or "other")
                where.setdefault(lab, n)
        if stack:
            stack = stack[: len(stack) - len(FEND.findall(line))] if FEND.findall(line) else stack + FLOAT.findall(line)
        else:
            stack += FLOAT.findall(line)
            stack = stack[: len(stack) - len(FEND.findall(line))]
        eq += len(re.findall(r"\\begin\{(?:equation|align|gather|multline)\*?\}", line))
        eq -= len(re.findall(r"\\end\{(?:equation|align|gather|multline)\*?\}", line))
        if h:
            last_head, pend = h.group(1), True
        elif line.strip() and not line.strip().startswith("\\label"):
            pend = False

REF = r"\\ref\{([^}]+)\}"
GROUP = re.compile(r"(Appendices|Appendix|Sections|Section|Chapters|Chapter)~((?:\\ref\{[^}]+\}(?:[~ ,]+(?:and[~ ,]*)?)?)+)")
same, skipped = [0], []


def target_word(lab):
    k = kind.get(lab)
    if k in ("section", "subsection", "subsubsection"):
        return "Section"
    if k == "chapter":
        return "Appendix" if appendix.get(where.get(lab, "")) else "Chapter"
    return None


def fix(m):
    word, body = m.group(1), m.group(2)
    labs = re.findall(REF, body)
    words = [target_word(l) for l in labs]
    if any(w is None for w in words):
        skipped.append((word, body, [kind.get(l) for l in labs]))
        return m.group(0)
    if len(set(words)) == 1:
        new = words[0] + ("s" if len(labs) > 1 else "") + "~" + body
    else:
        parts = re.split(r"([~ ,]+(?:and[~ ,]*)?)", body)
        new = "".join((words[j // 2] + "~" + p) if j % 2 == 0 else p for j, p in enumerate(parts))
    if new == m.group(0):
        same[0] += 1
    return new


changed = []
for n in files:
    name = n.name
    if name == PROTECTED:
        hits = [m.group(0)[:80] for m in GROUP.finditer(text[name])
                if any(kind.get(l) in ("section", "subsection", "subsubsection") and appendix.get(where.get(l, "")) for l in re.findall(REF, m.group(2)))]
        if hits:
            print("PROTECTED, not edited, %s: %d phrase(s) call a section inside an appendix 'Appendix'" % (name, len(hits)))
            for x in hits:
                print("     ", x)
        continue
    before = text[name]
    text[name] = GROUP.sub(fix, before)
    nb = sum(1 for a, b in zip(GROUP.finditer(before), GROUP.finditer(text[name])) if a.group(0) != b.group(0))
    if nb:
        changed.append((name, nb))
    if not dry and text[name] != before:
        bom = raw[name].startswith(b"\xef\xbb\xbf")
        n.write_bytes((b"\xef\xbb\xbf" if bom else b"") + (text[name].replace("\n", "\r\n") if b"\r\n" in raw[name] else text[name]).encode("utf-8"))

print("phrases already correct:", same[0])
print("phrases changed per file:", ", ".join("%s %d" % c for c in changed) or "none")
print("groups left alone:", len(skipped))
for w, b, ks in skipped[:40]:
    print("   %s~%s   kinds=%s" % (w, b[:70], ks))
unk = sorted(l for l, k in kind.items() if k in ("other", None) or (k or "").startswith(("equation", "float")))
print("labels that are floats, equations, or unclassified (%d)" % len(unk))
print("   unclassified:", ", ".join("%s[%s]" % (l, where[l][:2]) for l in unk if kind[l] in ("other", None)) or "none")
print("dry run" if dry else "WRITTEN")
