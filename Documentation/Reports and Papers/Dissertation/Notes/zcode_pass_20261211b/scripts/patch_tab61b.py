"""Convert Table 6.1 from a one-page float into a table that may break across pages with its header repeated
(the same longtable form the script map in Appendix D uses). Exact-match, asserted.

    D:\\Anaconda\\python.exe -I patch_tab61b.py [--dry]
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
F = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\60-sns.tex")
raw = F.read_bytes()
text = raw.decode("utf-8").replace("\r\n", "\n")
i = text.index("\\label{tab:sns_capability}")
a = text.rindex("\\begin{table}", 0, i)
b = text.index("\\end{table}\n", i) + len("\\end{table}\n")
old = text[a:b]
assert "\\begingroup\n\\singlespacing\n\\fontsize{10}{12}\\selectfont\n" in old
cap_long = old[old.index("\\caption[Tools developed or adapted for controller experiments]{"):]
cap_long = cap_long[: cap_long.index("}\n") + 2]
assert cap_long.endswith("}\n") and "sec:app_execution_provenance" in cap_long
cap_short = cap_long[: cap_long.index("]{") + 1] + " (continued)}\n"
body = old[old.index("\\midrule\n", old.index("\\toprule")) + len("\\midrule\n"): old.index("\\bottomrule")]
assert body.count("\\addlinespace[2pt]") == 6 and body.count(" & ") == 14
new = (r"""\begingroup
\singlespacing
\fontsize{10}{12}\selectfont
\begin{longtable}{@{}>{\raggedright\arraybackslash}p{0.21\textwidth}>{\raggedright\arraybackslash}p{\dimexpr 0.53\textwidth-24pt\relax}>{\raggedright\arraybackslash}p{0.26\textwidth}@{}}
""" + cap_long + r"""\toprule
Tools (Program) & Functionality & Test \\
\midrule
\endfirsthead
""" + cap_short + r"""\toprule
Tools (Program) & Functionality & Test \\
\midrule
\endhead
\midrule
\endfoot
\bottomrule
\endlastfoot
""" + body + r"""\end{longtable}
\endgroup
""")
text = text[:a] + new + text[b:]
print("Table 6.1 converted to a long table; rows kept:", body.count(" \\\\\n"), "| single spaced, 10 pt")
if "--dry" not in sys.argv:
    F.write_bytes((b"\xef\xbb\xbf" if raw.startswith(b"\xef\xbb\xbf") else b"") + (text.replace("\n", "\r\n") if b"\r\n" in raw else text).encode("utf-8"))
    print("WRITTEN")
print(new[:900])
