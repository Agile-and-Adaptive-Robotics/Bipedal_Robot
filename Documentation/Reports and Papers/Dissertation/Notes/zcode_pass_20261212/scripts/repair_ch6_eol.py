"""Repair: restore single CRLF line endings in 60-sns.tex and withdraw the [!htb] change.

    D:\\Anaconda\\python.exe -I repair_ch6_eol.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
P = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\60-sns.tex")
before = Path(r"D:\temp\zcode_pass_20261212\before_z49\60-sns.tex").read_bytes()
b = P.read_bytes()
assert before.count(b"\r\r\n") == 0 and before.count(b"\r\n") == before.count(b"\n"), "before-copy is not single CRLF"
fixed = b.replace(b"\r\r\n", b"\r\n")
old = b"\\begin{figure}[!htb]\r\n\\centering\r\n\\begin{minipage}[c]{0.72\\textwidth}"
assert fixed.count(old) == 1, fixed.count(old)
fixed = fixed.replace(old, b"\\begin{figure}[!htbp]\r\n\\centering\r\n\\begin{minipage}[c]{0.72\\textwidth}")
# the only difference from the before-copy must be the one added sentence
a, c = before.decode("utf-8"), fixed.decode("utf-8")
import difflib
diff = [l for l in difflib.unified_diff(a.splitlines(), c.splitlines(), lineterm="", n=0) if l.startswith(("+", "-")) and not l.startswith(("+++", "---"))]
print("lines that differ from the before-copy:", len(diff))
for l in diff:
    print("  ", l[:60], "...", l[-150:])
P.write_bytes(fixed)
print("line endings restored: CRLF", fixed.count(b"\r\n"), "of", fixed.count(b"\n"), "lines")
