"""Let the long coordinate tuple in Appendix C start a new line. Exact-match, asserted once.

    D:\\Anaconda\\python.exe -I patch_appc_line.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
F = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\94-AppendixC.tex")
raw = F.read_bytes()
text = raw.decode("utf-8").replace("\r\n", "\n")
old = "robot2372 includes an adductor magnus attachment update to $\\mathbf{P}_2=(-0.1357,-0.0929,0.0591)\\,\\unit{\\meter}$."
new = "robot2372 updates the attachment of the adductor magnus. Its second point becomes $\\mathbf{P}_2=(-0.1357,-0.0929,0.0591)\\,\\unit{\\meter}$."
assert text.count(old) == 1, text.count(old)
text = text.replace(old, new)
F.write_bytes((b"\xef\xbb\xbf" if raw.startswith(b"\xef\xbb\xbf") else b"") + (text.replace("\n", "\r\n") if b"\r\n" in raw else text).encode("utf-8"))
print("WRITTEN: Appendix C line rewritten so the tuple can start a line")
