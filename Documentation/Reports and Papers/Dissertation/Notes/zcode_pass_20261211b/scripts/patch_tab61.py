"""Set Table 6.1 single-spaced at 10 pt (the appendix tables already use this setting). Exact-match, asserted once.

    D:\\Anaconda\\python.exe -I patch_tab61.py [--dry]
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
F = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\60-sns.tex")
raw = F.read_bytes()
text = raw.decode("utf-8").replace("\r\n", "\n")
old_head = "\\centering\n\\footnotesize\n\\caption[Tools developed or adapted for controller experiments]"
new_head = "\\centering\n\\caption[Tools developed or adapted for controller experiments]"
assert text.count(old_head) == 1
text = text.replace(old_head, new_head)
old_body = "\\label{tab:sns_capability}\n\\begin{tabularx}"
new_body = "\\label{tab:sns_capability}\n\\begingroup\n\\singlespacing\n\\fontsize{10}{12}\\selectfont\n\\begin{tabularx}"
assert text.count(old_body) == 1
i = text.index(old_body)
text = text[:i] + new_body + text[i + len(old_body):]
old_end = "\\end{tabularx}\n\\end{table}\n"
i = text.index(old_end, text.index("\\label{tab:sns_capability}"))
text = text[:i] + "\\end{tabularx}\n\\endgroup\n\\end{table}\n" + text[i + len(old_end):]
print("patched Table 6.1: caption double spaced, body single spaced at 10 pt")
if "--dry" not in sys.argv:
    F.write_bytes((b"\xef\xbb\xbf" if raw.startswith(b"\xef\xbb\xbf") else b"") + (text.replace("\n", "\r\n") if b"\r\n" in raw else text).encode("utf-8"))
    print("WRITTEN")
