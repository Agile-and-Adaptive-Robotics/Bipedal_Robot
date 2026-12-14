"""Corrections Ben gave after the first build (11 December):
  1. Table 6.1 is a landscape one-page table (never broken across pages), single spaced, with fewer words.
  2. Table 6.2 uses fewer words per model.
  3. The statements that some routes did not develop force are removed.
  4. 'Trapezoidal' comes out of the Appendix C table caption.
Exact-match replacements asserted once.    D:\\Anaconda\\python.exe -I patch_ben2.py [--dry]
"""
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
CH = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation\Draft_ZCode_20261203\chapters")
dry = "--dry" in sys.argv
log = []


def load(name):
    raw = (CH / name).read_bytes()
    return raw, raw.decode("utf-8").replace("\r\n", "\n")


def save(name, raw, text):
    if not dry:
        (CH / name).write_bytes((b"\xef\xbb\xbf" if raw.startswith(b"\xef\xbb\xbf") else b"") +
                                (text.replace("\n", "\r\n") if b"\r\n" in raw else text).encode("utf-8"))


def rep(text, old, new):
    assert text.count(old) == 1, "found %d: %r" % (text.count(old), old[:80])
    log.append("rep  " + old[:64].replace("\n", " "))
    return text.replace(old, new)


# ============================================================ Chapter 6
raw, t = load("60-sns.tex")
a = t.index("\\begingroup\n\\singlespacing\n\\fontsize{10}{12}\\selectfont\n\\begin{longtable}")
b = t.index("\\end{longtable}\n\\endgroup\n", a) + len("\\end{longtable}\n\\endgroup\n")
old = t[a:b]
cap = [l for l in old.split("\n") if l.startswith("\\caption[Tools developed or adapted for controller experiments]{")][0]
body = old[old.index("\\endlastfoot\n") + len("\\endlastfoot\n"): old.index("\\end{longtable}")]
rows = [r.strip() for r in body.split("\\\\\n") if r.strip()]
assert len(rows) == 7, len(rows)
parsed = []
for r in rows:
    r = r.replace("\\addlinespace[2pt]", "").strip()
    p = r.split(" & ")
    assert len(p) == 3, p[0][:40]
    parsed.append(p)
KEYS = ["Model preparation scripts", "Conductance calculation", "Controller fitting", "SNS-Simscape block library",
        "MuJoCo--Simulink interface", "Sparse neural update", "Compliant-tendon muscle model"]
by = {}
for p in parsed:
    for k in KEYS:
        if p[0].startswith(k):
            by[k] = p
assert len(by) == 7
new = {
    "Model preparation scripts": (None,
        "Turn an OpenSim model or a SOLIDWORKS assembly into a MuJoCo or Simscape Multibody model: convert joints and muscle paths, mirror the robot's routes, align the reference frame, and calculate moment arms as attachments move.",
        "The converted human model reproduced OpenSim's muscle forces under a prescribed walking motion, verifying the converted paths and joint actions (Table~\\ref{tab:force-r2}; Section~\\ref{sec:app_conversion_repairs})."),
    "Conductance calculation": (None, None, "Isolated sensory pathways were stimulated in three controllers, verifying that each motor neuron reached its specified steady voltage (Section~\\ref{sec:app_fsa_design})."),
    "Controller fitting": (None, None, "The optimized settings were rerun in a fresh process before any intervention, verifying that the fitted controller reproduces its scored trial (Section~\\ref{sec:sns_repeatability_main})."),
    "SNS-Simscape block library": ("SNS-Simscape block library for Simulink and its \\texttt{SNSGui} editor (MATLAB)", None,
        "Knee and arm reflex demonstrations were built and run to verify the reflex response behavior (Section~\\ref{sec:sns_simulink_demos})."),
    "MuJoCo--Simulink interface": (None,
        "Connect a Simulink controller to a MuJoCo model: actuator commands go in, and joint and muscle measurements return to the Simulink sensory blocks.",
        "The same constant command went to one muscle through the interface and directly from Python, verifying that the five returned measurements agree (Section~\\ref{sec:app_signal_contracts})."),
    "Sparse neural update": (None, None,
        "The sparse update and the SNS-Toolbox calculation produced the same trajectories on one trial; the complete trial ran $6.82\\times$ faster and its neural updates $18.31\\times$ faster (Table~\\ref{tab:sns_runtime})."),
    "Compliant-tendon muscle model": (None, None,
        "A single muscle was moved through three sinusoidal length changes at fixed activation, verifying that its force follows OpenSim's (Section~\\ref{sec:sns_compliant_tendon})."),
}
out_rows = []
for k in KEYS:
    c1, c2, c3 = by[k]
    n1, n2, n3 = new[k]
    out_rows.append("%s & %s & %s \\\\" % (n1 or c1, n2 or c2, n3 or c3))
tab = (r"""\begin{sidewaystable}[p]
\centering
""" + cap + "\n" + r"""\label{tab:sns_capability}
\begingroup
\singlespacing
\fontsize{10}{11}\selectfont
\begin{tabularx}{\textheight}{@{}>{\raggedright\arraybackslash}p{0.21\textheight}>{\raggedright\arraybackslash}X>{\raggedright\arraybackslash}p{0.26\textheight}@{}}
\toprule
Tools (Program) & Functionality & Test \\
\midrule
""" + "\n\\addlinespace[3pt]\n".join(out_rows) + r"""
\bottomrule
\end{tabularx}
\endgroup
\end{sidewaystable}
""")
t = t[:a] + tab + t[b:]
log.append("Table 6.1: landscape one-page table, label restored, single spaced 10 pt, six cells shortened")

# Table 6.2: fewer words per model
a = t.index("Li--Deng walker & Li--Deng circuit &")
b = t.index("\\bottomrule\n\\end{tabularx}", a)
t = t[:a] + r"""Li--Deng walker & Li--Deng circuit & Hill-type muscles in AnimatLab\tnote{a} & Two-layer central pattern generator after \citet{deng_neuromechanical_2019}: pattern formation by joint, and one knee and ankle synergy. \\
 & Walker Two-Layer (W2L) & MuJoCo muscles, rigid tendon\tnote{b} & One rhythm generator per leg, with heel and toe contact returned to the circuit. W2L108 steps on a treadmill. \\
\midrule
Gait2392 human model & W2Lvar & MuJoCo muscles fitted to OpenSim\tnote{b} & W2L pattern formation spread over the human muscle pools. \\
 & BiW2Lvar+ & MuJoCo muscles fitted to OpenSim\tnote{b} & W2Lvar plus muscles that span two joints and the trunk muscles. \\
 & s3k & MuJoCo muscles fitted to OpenSim\tnote{b} & Four pattern-formation channels per leg, one per gait phase. \\
 & syn6 & MuJoCo muscles fitted to OpenSim\tnote{b} & Six pattern-formation channels per leg, each a muscle synergy taken from reference walking. \\
\midrule
Gait2392 robots & 256- and 264-neuron circuits & Braided pneumatic actuators\tnote{c} & Gait2392 with 27 pneumatic routes on each side: robot2327 (2019, one actuator per route) and robot2372 (parallel actuators and reverse tackles, Chapter~\ref{ch:torque}). \\
\midrule
AARL biped & 262-neuron controller with torque allocation & Ideal tension actuators, then BPAs\tnote{c} & The robot's own joints and linkages, converted from its computer-aided design assembly. \\
\midrule
Reflex demonstrations & Six-neuron reflex circuit & Thelen muscles, compliant tendon\tnote{d} & Knee: the reflex test from a doctor's office. Stretching the extensor excites it and inhibits the flexor. \\
 & Six-neuron reflex circuit & Braided pneumatic actuators\tnote{c} & Arm: a joint holds its position as the load in the hand grows. Both test the neuromechanical simulation abilities of SNS-Simscape. \\
\midrule
Inverted pendulums & Antagonistic postural circuit & Torque actuators\tnote{e} & One to three links on a fixed base recover upright after a push, with delayed sensory measurements. \\
""" + t[b:]
log.append("Table 6.2: description column shortened to one or two short sentences per model")
t = rep(t, "groups these bodies into six families and gives, for each, the synthetic nervous system built on it, its muscle or actuator model, and what it tested.",
        "groups these bodies into six families and gives, for each, the synthetic nervous system built on it, its muscle or actuator model, and a short description.")
t = rep(t, " The starting contraction assigned in that simulation allowed 44 of 54 routes to develop force.", "")
save("60-sns.tex", raw, t)

# ============================================================ Appendix D: routes that develop force
raw, t = load("95-AppendixD.tex")
t = rep(t, " All sites received pressure commands, while the force developed at each site depended on whether its actuators were taut.", "")
t = rep(t, " Of the 54 commanded routes, 44 developed force.", "")
t = rep(t, " Under the same conditions the right medial gastrocnemius could produce no force even at \\qty{620}{\\kPa}. Higher recruitment could therefore increase vastus force, whereas the gastrocnemius would require a change in how far contracted it starts, or in its routing, to develop force at those postures.",
        " Higher recruitment could therefore increase vastus force.")
save("95-AppendixD.tex", raw, t)

# ============================================================ Appendix C: caption without 'trapezoidal'
raw, t = load("94-AppendixC.tex")
t = rep(t, "\\caption{Torque and active-force coverage at each actuator site. Percentages are trapezoidal estimates of the included angular-domain fractions for that site.}",
        "\\caption{Torque and active-force coverage at each actuator site. Percentages are the portion of the evaluated range of joint angles over which each requirement is met.}")
save("94-AppendixC.tex", raw, t)

print("\n".join(log))
for name in ("60-sns.tex", "95-AppendixD.tex"):
    raw, t = load(name) if False else (None, (CH / name).read_bytes().decode("utf-8").replace("\r\n", "\n") if dry else t)
print("dry run" if dry else "WRITTEN")
