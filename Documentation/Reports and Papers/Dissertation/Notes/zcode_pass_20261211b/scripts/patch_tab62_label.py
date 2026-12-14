"""Table 6.2: the family label no longer says 'Gait2392 robots'. Exact-match, asserted once.

    D:\\Anaconda\\python.exe -I patch_tab62_label.py
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
F = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters\60-sns.tex")
raw = F.read_bytes()
text = raw.decode("utf-8").replace("\r\n", "\n")
old = ("Gait2392 robots & 256- and 264-neuron circuits & Braided pneumatic actuators\\tnote{c} & Gait2392 with 27 pneumatic routes on each side: "
       "robot2327 (2019, one actuator per route) and robot2372 (parallel actuators and reverse tackles, Chapter~\\ref{ch:torque}). \\\\")
new = ("robot2327 and robot2372 & 256- and 264-neuron circuits & Braided pneumatic actuators\\tnote{c} & Gait2392 with its muscles replaced by 27 pneumatic routes on each side. "
       "robot2327 is the 2019 version, with one actuator per route; robot2372 has parallel actuators and reverse tackles (Chapter~\\ref{ch:torque}). \\\\")
assert text.count(old) == 1, text.count(old)
text = text.replace(old, new)
F.write_bytes((b"\xef\xbb\xbf" if raw.startswith(b"\xef\xbb\xbf") else b"") + (text.replace("\n", "\r\n") if b"\r\n" in raw else text).encode("utf-8"))
print("WRITTEN: Table 6.2 family label is now robot2327 and robot2372")
