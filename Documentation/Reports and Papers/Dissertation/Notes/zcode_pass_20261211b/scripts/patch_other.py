"""Patch for the remaining files of the 11 December pass. Exact-match replacements asserted to occur once.
Before-copies: Dissertation\\Archive\\zcode_pass_20261211b_before\\

    D:\\Anaconda\\python.exe -I patch_other.py [--dry]
"""
import subprocess
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
REPO = Path(r"D:\GitHub\Bipedal_Robot")
REL = "Documentation/Reports and Papers/Dissertation/Draft_ZCode_20261203/"
DR = REPO / REL
CH = DR / "chapters"
dry = "--dry" in sys.argv
total = 0


def load(path):
    raw = path.read_bytes()
    return raw.startswith(b"\xef\xbb\xbf"), (b"\r\n" in raw), raw.decode("utf-8-sig").replace("\r\n", "\n")


def save(path, bom, crlf, text):
    if not dry:
        path.write_bytes((b"\xef\xbb\xbf" if bom else b"") + (text.replace("\n", "\r\n") if crlf else text).encode("utf-8"))


def patch(name, pairs):
    global total
    path = CH / name
    bom, crlf, text = load(path)
    for old, new in pairs:
        c = text.count(old)
        assert c == 1, "%s: expected 1, found %d: %r" % (name, c, old[:80])
        text = text.replace(old, new)
        total += 1
    print("%-20s %d replacements" % (name, len(pairs)))
    save(path, bom, crlf, text)


# abstract: the committed text, exactly
head = subprocess.run(["git", "-C", str(REPO), "show", "HEAD:" + REL + "chapters/02-abstract.tex"], capture_output=True).stdout
work = (CH / "02-abstract.tex").read_bytes()
if head.replace(b"\r\n", b"\n") == work.replace(b"\r\n", b"\n"):
    print("02-abstract.tex       already equal to the committed text")
else:
    if not dry:
        (CH / "02-abstract.tex").write_bytes(head.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n") if b"\r\n" in work else head.replace(b"\r\n", b"\n"))
    print("02-abstract.tex       restored to the committed text (%d -> %d bytes)" % (len(work), len(head)))
    total += 1

# main.tex: single-spaced lists and numbered subsubsections
path = DR / "main.tex"
bom, crlf, text = load(path)
for old, new in [("\\tableofcontents\n\\listoftables\n\\listoffigures\n",
                  "\\begin{singlespacing}\n\\tableofcontents\n\\listoftables\n\\listoffigures\n\\end{singlespacing}\n"),
                 ("\n\\begin{document}\n", "\n\\setcounter{secnumdepth}{3}\n\\begin{document}\n")]:
    assert text.count(old) == 1, old
    text = text.replace(old, new)
save(path, bom, crlf, text)
print("main.tex              2 replacements")
total += 2

patch("60-sns.tex", [
    ("rotates each hip and checks anterior knee motion", "rotates each hip and tests anterior knee motion"),
    ("the valve timing and the size of the force change were experimental assumptions (Appendix~\\ref{sec:app_signal_contracts}).",
     "the valve timing and the size of the force change were experimental assumptions (Appendix~\\ref{sec:app_force_cost})."),
    ("A separate sensitivity test varied the delivered force with filtered route velocity (Appendix~\\ref{sec:app_force_cost}), an assumed stand-in rather than an identified hysteresis of the physical BPA.",
     "The adjustment of delivered force with filtered route velocity is an assumed stand-in rather than an identified hysteresis of the physical BPA."),
])
patch("70-overall.tex", [
    ("measuring the time required to check them, would show", "measuring the time required to verify them, would show"),
    ("The pneumatic CAD model of the AARL robot identified two quantities that must be checked on the assembled robot before testing the controller.",
     "The pneumatic AARL biped identified two quantities that must be measured on the assembled robot before testing the controller."),
    ("In the Gait2392 robot counterpart the feet alternately accepted load, but the knees remained deeply flexed.",
     "On robot2372 the feet alternately accepted load, but the knees remained deeply flexed."),
    ("An improved CAD model or a moved actuator attachment on the robot enters at the step",
     "An improved model of the AARL biped or a moved actuator attachment on the robot enters at the step"),
    ("Route length and moment arm are then checked at several joint postures against the previous model, because a moved attachment changes both.",
     "Route length and moment arm are then compared at several joint postures with the previous model, because a moved attachment changes both."),
    ("in the order used for the CAD robot (Section~\\ref{sec:sns_cad_methods}).", "in the order used for the AARL biped (Section~\\ref{sec:sns_cad_methods})."),
    ("and the conversion checks are repeated for the muscles that moved", "and the conversion tests are repeated for the muscles that moved"),
])
patch("80-conclusion.tex", [
    ("The CAD model of the AARL robot brought the neural controller", "The AARL biped brought the neural controller"),
])
patch("92-AppendixA.tex", [
    ("and the rerouted robot counterpart each specify \\texttt{Thelen2003Muscle} for all 92 muscles.",
     "and the rerouted robot model (\\texttt{gait2392\\_robotbody}) each specify \\texttt{Thelen2003Muscle} for all 92 muscles."),
])
patch("93-AppendixB.tex", [
    ("with selected connections enabled or removed", "with chosen connections enabled or removed"),
    ("Structural checks confirmed that", "Structural tests confirmed that"),
    ("\\textbf{Residual or check}", "\\textbf{Residual or verification}"),
])
patch("94-AppendixC.tex", [
    ("The robot-body model includes an adductor magnus attachment update", "robot2372 includes an adductor magnus attachment update"),
    ("to all 27 muscle-actuators of the robot-body model and remains work in progress.", "to all 27 muscle-actuators of robot2372 and remains work in progress."),
    ("All but one selected route violated the feasibility constraints", "All but one chosen route violated the feasibility constraints"),
])
patch("30-torque.tex", [
    ("the expanded design selects the best transmission configuration at each of the 27 actuator sites",
     "the expanded design chooses the best transmission configuration at each of the 27 actuator sites"),
])
print("total replacements:", total, "| dry run" if dry else "| WRITTEN")
