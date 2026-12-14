"""Generate every numeric table of the worked example FSA_WORKED_EXAMPLE.tex (read only; no simulation is run).

    D:\\Anaconda\\python.exe -I fsa_solution_tables.py --graded <folder> --out <folder> [--spinal <folder>]
                                                                      [--models <folder>] [--toolbox <folder>]

--graded  folder holding {s3k,w2lvar,syn6}_graded_design.json, the ledgers written by graded_profile.py
--out     folder that receives FSA_WORKED_EXAMPLE_tables.tex (all tables) and FSA_tab_<name>.tex (each table
          alone); the note reads the latter with \\input
--spinal  this folder; found automatically as the nearest folder above this file that holds params.py
--models  folder holding the native AnimatLab models; default: the Neuromechanical_Models folder of the repository
          that holds the spinal folder
--toolbox folder of the installed sns_toolbox package; default: the package this interpreter can import, else the
          package of the myo environment beside this interpreter.  The table of reversal potentials reads the
          defaults of the package; without a package that table stops the script

Timing, Euler poles, the pool step, and the feedback loop are recomputed here with the formulas of
fsa_design_20261101/graded_profile.py.  The family designs are summarized from the ledgers.  The tuned values
come from the winner files named in SEARCH, paired with the bounds declared in the family's staged-search script.
The table of reversal potentials, operating ranges, and the persistent-sodium channel reads the model's values
from the code, the native values from two AnimatLab exports, and the toolbox defaults from the installed toolbox;
it quotes the values of Szczecinski, Hunt, and Quinn (2017).
"""
import argparse
import importlib.util
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def _default_spinal():
    here = Path(__file__).resolve().parent
    for folder in (here, *here.parents):
        if (folder / "params.py").is_file():
            return folder
    return here


_ap = argparse.ArgumentParser(description="Generate the numeric tables of FSA_WORKED_EXAMPLE.tex.")
_ap.add_argument("--graded", required=True, type=Path, help="folder holding {s3k,w2lvar,syn6}_graded_design.json")
_ap.add_argument("--out", required=True, type=Path, help="output folder for FSA_WORKED_EXAMPLE_tables.tex and FSA_tab_<name>.tex")
_ap.add_argument("--spinal", default=_default_spinal(), type=Path, help="spinal folder (default: the nearest folder above this file with params.py)")
_ap.add_argument("--models", default=None, type=Path, help="folder of the native AnimatLab models (default: the Neuromechanical_Models folder of the repository that holds the spinal folder)")
_ap.add_argument("--toolbox", default=None, type=Path, help="folder of the installed sns_toolbox package (default: the package this interpreter can import, else the myo environment beside it)")
_args = _ap.parse_args()
SPINAL, GRADED, OUT = _args.spinal, _args.graded, _args.out / "FSA_WORKED_EXAMPLE_tables.tex"
if not (SPINAL / "params.py").is_file():
    sys.exit(f"--spinal {SPINAL} holds no params.py")
for _fam in ("s3k", "w2lvar", "syn6"):
    if not (GRADED / f"{_fam}_graded_design.json").is_file():
        sys.exit(f"--graded {GRADED} holds no {_fam}_graded_design.json")
OUT.parent.mkdir(parents=True, exist_ok=True)
DT, T_STRIDE, BUDGET, GM, TAU_OLD = 0.002, 0.559, 10.0, 1.0, 0.020   # s, s, deg, uS, s
F1, FD = 1.0 / T_STRIDE, 4.0 / T_STRIDE
E_EXC, E_INH, R = 8.0, -5.0, 5.0                                     # mV
KINDS = ("Ia_homonymous", "II_homonymous", "Ib_autogenic", "Ia_reciprocal_pool")
KIND_LABEL = {"Ia_homonymous": "Ia sensory neuron $\\rightarrow$ own motor neuron pool",
              "II_homonymous": "II sensory neuron $\\rightarrow$ own motor neuron pool",
              "Ib_autogenic": "Ib sensory neuron $\\rightarrow$ own motor neuron pool",
              "Ia_reciprocal_pool": "Ia interneurons $\\rightarrow$ antagonist motor neuron pools"}
FAMILY_LABEL = {"s3k": "s3k", "w2lvar": "W2Lvar", "syn6": "syn6"}
SEARCH = {   # family: (bounds files in priority order, [(column heading, winner file)])
    "s3k": (["_curriculum.py"],
            [("Stage-4 set", "decomp_winner_s3k_mutfix.json"), ("Wean round 8", "reports_20261016/wean_human/round8_best3.json")]),
    "w2lvar": (["_curriculum_w2lvar.py"], [("Tuned set", "decomp_winner_w2lvar.json")]),
    "syn6": (["_curriculum_syn6.py"], [("Tuned set", "decomp_winner_syn6.json")]),
}
EXTRA_BOUNDS = {   # bounds that are not literal arguments of a suggest call
    "drive_scale": ("0.05", "0.40"),   # wean_tune_20261016.py, SCALE_RANGE[8] (round 8)
}
L = []


def fnum(x, sig=6):
    if isinstance(x, bool):
        return "1" if x else "0"
    if isinstance(x, int):
        return str(x)
    if x == 0:
        return "0"
    return f"{x:.{sig}g}"


def ms(x, sig=4):
    return f"{x * 1e3:.{sig}f}"


def table(label, caption, colspec, header, rows, size="\\small", colsep=None):
    n = len(re.findall(r"[lrc]|p\{[^}]*\}", re.sub(r">\{[^}]*\}", "", colspec)))     # column prefixes like >{\raggedright\arraybackslash} are not columns
    assert all(len(row) == n == len(header) for row in rows), (label, n, len(header), [len(row) for row in rows])
    start = len(L)
    # !ht: placed here when the table fits, otherwise at the top of the next page even if it fills most of the page
    L.append("\\begin{table}[!ht]\n\\centering")
    if colsep:
        L.append(f"\\setlength{{\\tabcolsep}}{{{colsep}pt}}")
    L.append("\\caption{" + caption + "}\n\\label{" + label + "}" + size)
    L.append("\\begin{tabular}{@{}" + colspec + "@{}}\n\\toprule")
    L.append(" & ".join(header) + " \\\\\n\\midrule")
    for row in rows:
        L.append(" & ".join(row) + " \\\\")
    L.append("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
    # the same table alone, so that the note can place each one next to its section
    OUT.with_name(f"FSA_tab_{label.split(':')[1]}.tex").write_text("\n".join(L[start:]) + "\n", encoding="utf-8")


# ---------------------------------------------------------------- timing, as apply_profile solves it
w = 2 * math.pi * FD
phi = math.radians(BUDGET)
theta = w * DT
tau_cont = math.tan(phi) / w
t_ = math.tan(phi - theta)
a_enc = t_ / (math.sin(theta) + t_ * math.cos(theta))
tau_enc = DT / (1 - a_enc)


def hd(f, tau, dt=DT):
    """Discrete transfer function of the explicit-Euler low-pass: input sampled at t_n, output timestamped t_n+dt."""
    th = 2 * math.pi * f * dt
    a = 1 - dt / tau
    return (1 - a) * np.exp(-1j * th) / (1 - a * np.exp(-1j * th))


def lag_gain(f, tau):
    H = hd(f, tau)
    return math.degrees(-np.angle(H)), abs(H)


def sim_lag(f, tau, n=1500):
    """The run that probe_encoder performs: 2 ms Euler updates, sine fitted to the last 2 s."""
    c = tau * GM
    v, obs = 0.0, []
    for step in range(n):
        i = 0.5 + 0.5 * math.sin(2 * math.pi * f * step * DT)
        v += DT * (-GM * v + i) / c
        obs.append(v)
    time = (np.arange(n) + 1) * DT
    obs = np.array(obs)
    k = np.linalg.lstsq(np.column_stack((np.ones(n - 500), np.sin(2 * math.pi * f * time[500:]), np.cos(2 * math.pi * f * time[500:]))), obs[500:], rcond=None)[0]
    return -math.degrees(math.atan2(k[2], k[1])), math.hypot(k[1], k[2]) / 0.5


l1, g1 = lag_gain(F1, tau_enc)
ld, gd = lag_gain(FD, tau_enc)
cd, cgd = lag_gain(FD, tau_cont)
o1, og1 = lag_gain(F1, TAU_OLD)
od, ogd = lag_gain(FD, TAU_OLD)
s1, sg1 = sim_lag(F1, tau_enc)
sd, sgd = sim_lag(FD, tau_enc)
assert abs(s1 - l1) < 1e-4 and abs(sd - ld) < 1e-4, "simulation does not reproduce the predicted lag"
rows = [
    ["Design clock: one fast stride, $T$", "0.559 s", "profile input"],
    ["Stride fundamental, $f_1=1/T$", f"{F1:.6f} Hz", "profile input"],
    ["Fourth harmonic, $f_d=4/T$", f"{FD:.6f} Hz", "profile input"],
    ["Phase budget per encoder, $\\phi$", "10$^\\circ$", "profile input"],
    ["One update at $f_d$: $\\theta=2\\pi f_d\\Delta t$", f"{math.degrees(theta):.6f}$^\\circ$", "Eq.~\\ref{eq:theta}"],
    ["Continuous bound, $\\tan\\phi/\\omega_d$", f"{ms(tau_cont)} ms", "Eq.~\\ref{eq:contbound}"],
    ["Euler pole, $a$", fnum(a_enc, 9), "Eq.~\\ref{eq:pole_solve}"],
    ["Solved time constant, $\\Delta t/(1-a)$", f"{ms(tau_enc, 6)} ms", "Eq.~\\ref{eq:tau_solve}"],
    ["Time constant of the discrete pole, $-\\Delta t/\\ln a$", f"{ms(-DT / math.log(a_enc), 6)} ms", "Eq.~\\ref{eq:discrete_h}"],
    ["Ratio $\\Delta t/\\tau$ (must be $\\le 1$)", f"{DT / tau_enc:.6f}", "Eq.~\\ref{eq:pole}"],
    ["Encoder capacitance, $\\tau G_m$", f"{tau_enc * GM * 1e3:.4f} nF", "Eq.~\\ref{eq:cap}"],
    [f"Solved encoder at $f_1$: lag (gain)", f"{l1:.5f}$^\\circ$ ({g1:.6f} mV/nA)", "Eq.~\\ref{eq:discrete_h}"],
    [f"Solved encoder at $f_d$: lag (gain)", f"{ld:.5f}$^\\circ$ ({gd:.6f} mV/nA)", "Eq.~\\ref{eq:discrete_h}"],
    [f"At $f_d$, if the continuous bound were used", f"{cd:.5f}$^\\circ$ ({cgd:.6f} mV/nA)", "Eq.~\\ref{eq:discrete_h}"],
    [f"Original 20 ms encoder at $f_1$: lag (gain)", f"{o1:.5f}$^\\circ$ ({og1:.6f} mV/nA)", "Eq.~\\ref{eq:discrete_h}"],
    [f"Original 20 ms encoder at $f_d$: lag (gain)", f"{od:.5f}$^\\circ$ ({ogd:.6f} mV/nA)", "Eq.~\\ref{eq:discrete_h}"],
    [f"Solved encoder at $f_1$, Euler simulation", f"{s1:.5f}$^\\circ$ ({sg1:.5f} mV/nA)", "\\texttt{probe\\_encoder}"],
    [f"Solved encoder at $f_d$, Euler simulation", f"{sd:.5f}$^\\circ$ ({sgd:.5f} mV/nA)", "\\texttt{probe\\_encoder}"],
    ["Sensor sample 0 to $\\Delta t$ old adds, at $f_d$ / $f_1$", f"0 to {360 * FD * DT:.6f}$^\\circ$ / 0 to {360 * F1 * DT:.6f}$^\\circ$", "outside the budget"],
]
table("tab:timing", "Timing solution of \\texttt{apply\\_profile}, applied to every sensory encoder of the three families. The simulation rows repeat the check that \\texttt{probe\\_encoder} performs (1500 updates of 2 ms, sine fitted to the last 2 s).", "lll",
      ["Quantity", "Value", "Where"], rows, colsep=4)

# ---------------------------------------------------------------- Elmore delays (R*C = C/G)
wm = 2 * math.pi * FD


def elmore_row(name, tau):
    return [name, ms(tau), ms(tau * math.log(2)), ms(tau), ms(2.2 * tau), f"{math.degrees(math.atan(wm * tau)):.3f}$^\\circ$"]


tau_mn_ia = 0.030 / (GM + 0.5 * 0.2)
tau_mn_ib = 0.030 / (GM + 0.357143 * 0.2)
table("tab:elmore", "Elmore delay $\\tau=C/G$ of each element on the shortest sensory pathway (Ia or II sensory neuron $\\rightarrow$ motor neuron pool), and the lag that the element would cause at $f_d=7.1556$ Hz as a continuous first-order low-pass. Times in ms. Capacitances and conductances are the compiled values of the s3k family. MN is a motor neuron pool, PF a pattern-formation neuron, RG a rhythm-generator neuron.", "p{5.3cm}rrrrr",
      ["Element", "$\\tau$", "50\\%", "63.2\\%", "10--90\\%", "Lag at $f_d$"],
      [elmore_row("Sensory encoder, solved", tau_enc),
       elmore_row("Sensory encoder, original 20 ms", TAU_OLD),
       elmore_row("MN pool, Ia or II synapse at $0.1\\,\\mu$S", tau_mn_ia),
       elmore_row("MN pool, Ib or reciprocal synapse at $0.0714\\,\\mu$S", tau_mn_ib),
       elmore_row("PF neuron", 0.080),
       elmore_row("RG membrane", 0.050),
       elmore_row("RG inactivation gate $h$", 0.350),
       ["Sum, encoder and MN pool (Ia or II)", ms(tau_enc + tau_mn_ia), "---", "---", "---",
        f"{math.degrees(math.atan(wm * tau_enc)) + math.degrees(math.atan(wm * tau_mn_ia)):.3f}$^\\circ$"],
       ["Sum, encoder and MN pool (Ib or reciprocal)", ms(tau_enc + tau_mn_ib), "---", "---", "---",
        f"{math.degrees(math.atan(wm * tau_enc)) + math.degrees(math.atan(wm * tau_mn_ib)):.3f}$^\\circ$"]],
      size="\\scriptsize", colsep=3)

# ---------------------------------------------------------------- explicit-Euler poles
pole_rows = []
for label, g, c in (("Sensory encoder, solved", GM, tau_enc * GM), ("MN pool, no synapse", GM, 0.030),
                    ("MN pool, Ia synapse at $0.1\\,\\mu$S", 1.1, 0.030),
                    ("MN pool, Ib synapse at $0.0714\\,\\mu$S", 1.0714286, 0.030),
                    ("W2L MN pool, PF synapse at full drive", 3.0, 0.030)):
    a = 1 - DT * g / c
    pole_rows.append([label, f"{g:.4f}", f"{c * 1e3:.4f}", fnum(a), "yes" if 0 <= a < 1 else "no", f"{c / DT:.4f}", f"{2 * c / DT:.4f}"])
table("tab:poles", "Pole $a=1-\\Delta t\\,G/C$ of the explicit-Euler update for several elements at $\\Delta t=2$ ms. $G$ in $\\mu$S, $C$ in nF, and the last two columns in $\\mu$S: the total conductance at which the update stops being monotone, and the conductance at which it starts to grow.", "p{5.6cm}rrrrrr",
      ["Element", "$G$", "$C$", "$a$", "Monotone", "$C/\\Delta t$", "$2C/\\Delta t$"], pole_rows, size="\\scriptsize", colsep=3)

# ---------------------------------------------------------------- pool step (Ia -> MN)
g_syn = 0.5 * 0.2
v_star = (2.5 + g_syn * E_EXC) / (GM + g_syn)
step_rows = []
for dt in (0.002, 0.05e-3, 0.01e-3):
    v, t_half, t_63 = 2.5, None, None
    for k in range(1, int(0.2 / dt) + 1):
        v += dt * (-GM * v + 2.5 + g_syn * (E_EXC - v)) / 0.030
        if t_half is None and v >= 2.5 + 0.5 * (v_star - 2.5):
            t_half = k * dt
        if t_63 is None and v >= 2.5 + 0.632 * (v_star - 2.5):
            t_63 = k * dt
    step_rows.append([f"{dt * 1e3:g}", f"{v:.6f}", ms(t_half), ms(t_63)])
table("tab:poolstep", "Step response of one motor neuron pool (Ia synapse of $0.5\\,\\mu$S at one fifth of its maximum, pool held at 2.5 mV by a 2.5 nA bias, source stepping from 0 to 1 mV), integrated with explicit Euler at three update intervals. The rise times are the first sample at or past the level. The analytic values are a final voltage of 3.0 mV, $\\tau_{\\mathrm{eff}}=27.2727$ ms, the 50\\% point at $\\tau\\ln 2=18.9040$ ms, and the 63.2\\% point at 27.2727 ms.", "rrrr",
      ["Update $\\Delta t$ (ms)", "Voltage after 0.2 s (mV)", "50\\% rise (ms)", "63.2\\% rise (ms)"], step_rows, size="\\footnotesize", colsep=4)
enc_release = tau_enc * math.log(4)

# ---------------------------------------------------------------- feedback loop (W2L Renshaw defaults)
g_e, g_i, C = 1.0, 0.5, 0.030
V1 = 2.5
V2 = g_e * (V1 / R) * E_EXC / (GM + g_e * (V1 / R))
I1 = GM * V1 - g_i * (V2 / R) * (E_INH - V1)
A = np.array([[-(GM + g_i * (V2 / R)) / C, (g_i / R) * (E_INH - V1) / C],
              [(g_e / R) * (E_EXC - V2) / C, -(GM + g_e * (V1 / R)) / C]])
ev = np.linalg.eigvals(A)
Lg = A[0, 1] * A[1, 0] / (A[0, 0] * A[1, 1])
det = np.linalg.det(A)
dc_closed = (-A[1, 1] / C) / det
dc_frozen = 1 / (GM + g_i * (V2 / R))
dt = 0.02e-3
v = np.array([V1 + 0.5, V2])
tr = []
for _ in range(int(0.15 / dt)):
    ge = g_e * min(max(v[0] / R, 0), 1)
    gi = g_i * min(max(v[1] / R, 0), 1)
    v = v + dt * np.array([(-GM * v[0] + I1 + gi * (E_INH - v[0])) / C, (-GM * v[1] + ge * (E_EXC - v[1])) / C])
    tr.append(v.copy())
tr = np.array(tr)
t = (np.arange(len(tr)) + 1) * dt
x = tr[:, 0] - V1
neg = np.flatnonzero(x < 0)
imin = int(np.argmin(x))
alpha, beta = ev.real[0], abs(ev.imag[0])
c = (A[0, 0] * 0.5 - alpha * 0.5) / beta          # x1(t) = e^{alpha t}(0.5 cos(bt) + c sin(bt))
gamma = math.atan2(c, 0.5)
t_zero = (math.pi / 2 + gamma) / beta
t_min = (math.pi + math.atan2(alpha, beta) + gamma) / beta
x_min = math.hypot(0.5, c) * math.exp(alpha * t_min) * math.cos(beta * t_min - gamma)
sim = (t[neg[0]] if neg.size else float("nan"), t[imin], x[imin] * 1e3, x[-1] * 1e3)
# The two neurons are two first-order lags, so the lag of the continuous open loop is atan(w tau1) + atan(w tau2):
# 90 degrees at a finite frequency, and 180 degrees only as the frequency grows without bound, where the gain is zero.
tau1_c, tau2_c = 1 / abs(A[0, 0]), 1 / abs(A[1, 1])
w90 = 1 / math.sqrt(tau1_c * tau2_c)
assert abs((math.atan(w90 * tau1_c) + math.atan(w90 * tau2_c)) - math.pi / 2) < 1e-12
L90 = abs(Lg) / math.sqrt(1 + (w90 * tau1_c) ** 2) / math.sqrt(1 + (w90 * tau2_c) ** 2)
# As the 2 ms Euler update makes the loop, each synapse reads the voltage of the previous update, so each
# cross-coupling is dt*A_ij / (z - (1 + dt*A_jj)) and the open loop is their product. That loop does reach 180 degrees.
p1, p2 = 1 + DT * A[0, 0], 1 + DT * A[1, 1]
assert abs(DT * DT * A[0, 1] * A[1, 0] / ((1 - p1) * (1 - p2)) - Lg) < 1e-9


def loop_euler(f):
    th = 2 * math.pi * f * DT
    z = complex(math.cos(th), math.sin(th))
    return DT * DT * A[0, 1] * A[1, 0] / ((z - p1) * (z - p2))


_f = np.linspace(1.0, 0.499 / DT, 400001)
_val = [loop_euler(f) for f in _f]
_ph = np.unwrap(np.array([math.atan2(v.imag, v.real) for v in _val]))   # just below +pi at low frequency; the lag is pi minus this angle
_lag = math.pi - _ph
_k = int(np.argmax(_lag >= math.pi))                                 # 180 degrees of lag beyond the sign reversal
assert _lag[_k] >= math.pi, (_lag.min(), _lag.max())
f_x, L_x = float(_f[_k]), abs(_val[_k])
table("tab:renshaw", "One feedback loop of W2L solved two ways: the Jacobian linearized at the operating point, and the full Euler simulation with the synapse fractions clipped at 0 and 1. The motor neuron starts 0.5 mV above its operating voltage and receives no other input.", "p{7.6cm}p{7.6cm}",
      ["Quantity", "Value"],
      [["Motor neuron voltage at the operating point", f"{V1:.4f} mV"],
       ["Renshaw cell voltage at the operating point", f"{V2:.6f} mV"],
       ["Bias current that holds the motor neuron there", f"{I1:.5f} nA"],
       ["Jacobian $A$, first row (s$^{-1}$)", f"$[{A[0, 0]:.4f},\\ {A[0, 1]:.4f}]$"],
       ["Jacobian $A$, second row (s$^{-1}$)", f"$[{A[1, 0]:.4f},\\ {A[1, 1]:.4f}]$"],
       ["Eigenvalues of $A$ (s$^{-1}$)", f"${alpha:.4f} \\pm {beta:.4f}\\,j$"],
       ["Trace (s$^{-1}$) and determinant (s$^{-2}$) of $A$", f"${np.trace(A):.4f}$ and ${det:.1f}$"],
       ["Loop gain $A_{12}A_{21}/(A_{11}A_{22})$", f"${Lg:.5f}$"],
       ["Time constant of the decay", f"{1 / abs(alpha) * 1e3:.3f} ms"],
       ["Frequency of the damped ringing", f"{beta / (2 * math.pi):.4f} Hz"],
       ["Frequency at which the lag of the two neurons sums to $90^\\circ$", f"{w90 / (2 * math.pi):.4f} Hz"],
       ["Loop gain at that frequency", f"{L90:.4f}"],
       ["Lag of the continuous loop at higher frequencies", "approaches $180^\\circ$ only as the frequency grows without bound, so no increase of the two conductances can make this loop oscillate"],
       ["Frequency at which the lag reaches $180^\\circ$ in the 2 ms Euler update", f"{f_x:.4f} Hz"],
       ["Loop gain there, and the gain margin to oscillation", f"{L_x:.4f}; {1 / L_x:.1f}$\\times$"],
       ["Steady response to a 1 nA bias step, no Renshaw synapses", f"{1 / GM:.5f} mV/nA"],
       ["Same, Renshaw conductance present and Renshaw voltage fixed", f"{dc_frozen:.5f} mV/nA"],
       ["Same, loop closed (linear prediction)", f"{dc_closed:.5f} mV/nA"],
       ["Simulated: first return to the operating voltage", f"{sim[0] * 1e3:.3f} ms"],
       ["Linear prediction: first return", f"{t_zero * 1e3:.3f} ms"],
       ["Simulated: largest undershoot", f"${sim[2]:.2f}$ $\\mu$V at {sim[1] * 1e3:.3f} ms"],
       ["Linear prediction: largest undershoot", f"${x_min * 1e3:.2f}$ $\\mu$V at {t_min * 1e3:.3f} ms"],
       ["Simulated: offset remaining after 0.15 s", f"${sim[3]:.3f}$ $\\mu$V"]], size="\\footnotesize")

# ---------------------------------------------------------------- family designs
designs = {fam: json.loads((GRADED / f"{fam}_graded_design.json").read_text(encoding="utf-8")) for fam in SEARCH}
def summarize(d):
    """The fields of one saved ledger that the tables read (the summary the former family_designs.py wrote)."""
    led = d["ledger"]
    return dict(
        census=d["reference"]["census"],
        default_off_exact=d["reference"].get("default_off_exact"),
        encoder_tau_s=led["encoder_tau_s"],
        encoders=len(led["encoders"]),
        pools=len(led["pools"]),
        modified_edges=len(led["modified_edges"]),
        pool_dynamics={k: dict(fan_in=v["fan_in"], effective_tau_s=v["effective_tau_s"], transient_error_mV=v["transient_error_mV"], final_error_mV=v["final_contract_error_mV"])
                       for k, v in d["pathway_checks"]["representatives"].items()},
        encoder_frequency_response=[dict(f_Hz=round(x["frequency_Hz"], 5), phase_deg=round(x["measured_phase_deg"], 4), predicted_phase_deg=round(x["predicted_phase_deg"], 4), gain_mV_per_nA=round(x["measured_gain_mV_per_nA"], 5))
                                    for x in d["encoder_checks"]["results"]],
        encoder_step_checks=[dict(i=x["input_nA"], v=round(x["measured_voltage_mV"], 5), frac=round(x["outgoing_fraction"], 5)) for x in d["encoder_checks"]["steady_step_checks"]],
        max_local_linear_target_error_mV=max(v["maximum_local_linear_target_error_mV"] for v in d["range_and_fanin_checks"]["amplitude_and_operating_points"].values()),
        max_simultaneous_nonadditivity_mV=d["range_and_fanin_checks"]["maximum_simultaneous_nonadditivity_mV"],
        mirror_pairs=led["bilateral_modified_edge_pairs"])


digest = {fam: summarize(designs[fam]) for fam in SEARCH}


def src_list(e):
    s = e["source_voltage_mV"]
    return s if isinstance(s, list) else [s]


cond_rows = []
for kind in KINDS:
    delta = designs["s3k"]["ledger"]["profile"]["contracts"][kind]
    cells, n_edges = [], 0
    for fam in SEARCH:
        edges = [e for e in designs[fam]["ledger"]["modified_edges"] if e["kind"] == kind]
        gs = [e["g_uS"] for e in edges]
        src = sorted({round(s, 6) for e in edges for s in src_list(e)})
        gtxt = fnum(min(gs), 5) if abs(max(gs) - min(gs)) < 1e-9 else fnum(min(gs), 5) + "\\text{--}" + fnum(max(gs), 5)   # the caller sets the cell in math mode
        cells.append(f"${gtxt}$ ({', '.join(f'{s:.2f}' for s in src)})")
        n_edges = len(edges)
    cond_rows.append([KIND_LABEL[kind], f"${delta:+.1f}$", str(n_edges), *cells])
table("tab:sol_cond", "Conductance solutions of the four feedback pools for the three families. Each family cell gives the maximum conductance $\\bar g$ in $\\mu$S (a range when the pool has several synapses) and, in parentheses, the voltage in mV of the presynaptic neuron when the sensory encoder that drives it receives the 1 nA probe. The contract is the wanted change of the pool voltage in mV at the probe, around an operating voltage of 2.5 mV.", "p{3.9cm}rrp{2.75cm}p{2.75cm}p{2.75cm}",
      ["Pool", "Contract", "Syn.", "s3k", "W2Lvar", "syn6"], cond_rows, size="\\scriptsize", colsep=3)

check_rows = []
for fam in SEARCH:
    row, led, pc = digest[fam], designs[fam]["ledger"], designs[fam]["pathway_checks"]
    dyn = row["pool_dynamics"]
    taus = sorted({round(v["effective_tau_s"], 9) for v in dyn.values()})
    errs = max(max(abs(v["transient_error_mV"]), abs(v["final_error_mV"])) for v in dyn.values())
    fr = row["encoder_frequency_response"]
    ratios = sorted({c["probe_amplitude_ratio"] for c in designs[fam]["range_and_fanin_checks"]["amplitude_and_operating_points"]["Ia_homonymous"]["cases"]})
    ops = sorted({c["operating_post_mV"] for c in designs[fam]["range_and_fanin_checks"]["amplitude_and_operating_points"]["Ia_homonymous"]["cases"]})
    check_rows.append([FAMILY_LABEL[fam], "/".join(map(str, row["census"])), f"{row['encoders']}", f"{row['pools']}", f"{row['modified_edges']}", f"{row['mirror_pairs']}",
                       f"{row['encoder_tau_s'] * 1e3:.4f}", " and ".join(f"{x * 1e3:.4f}" for x in taus),
                       f"{fr[0]['phase_deg']:.4f} / {fr[1]['phase_deg']:.1f}", f"$<10^{{-14}}$",
                       f"{row['max_local_linear_target_error_mV']:.4f}", f"{row['max_simultaneous_nonadditivity_mV']:.4f}",
                       "yes" if row["default_off_exact"] else "no"])
    print(f"{fam}: amplitude ratios {ratios} | operating voltages {ops} | pool errors {pc['all_pool_static_error_max_mV']:.2e}, {errs:.2e} | step checks {[(s['i'], s['v'], s['frac']) for s in row['encoder_step_checks']]}")
assert all(len(r) == 13 for r in check_rows)
check_names = ["Census of the compiled network", "Sensory encoders", "Pools", "Synapses changed", "Left/right pairs", "Encoder time constant (ms)",
               "Pool time constant (ms)", "Encoder lag at $f_1$ / $f_d$ ($^\\circ$)", "Pool error (mV)", "Local linearity error (mV)", "Non-additivity (mV)", "Default build when the profile is off"]
cols = list(zip(*check_rows))
check_t = [[check_names[i], *cols[i + 1]] for i in range(len(check_names))]
table("tab:sol_checks", "Checks recorded for each saved design by \\texttt{verify\\_profile}, \\texttt{probe\\_pools}, \\texttt{probe\\_encoder}, and \\texttt{probe\\_ranges\\_and\\_fanin}, functions of \\texttt{graded\\_profile.py}. The census is the builder's identification of the compiled network. Pool error is the largest departure from the wanted voltage in the isolated-pathway runs. Local linearity error is the largest departure from a linearly scaled target when the pools are re-evaluated at other operating voltages and input amplitudes. Non-additivity is the largest departure when all four pools act on one motor neuron at once.", "p{6.4cm}rrr",
      ["Quantity", "s3k", "W2Lvar", "syn6"], check_t, size="\\footnotesize")

# ---------------------------------------------------------------- search bounds and tuned values
CALL = re.compile(r"suggest_(float|int)\(\s*(['\"])(.+?)\2\s*,\s*([^,]+?)\s*,\s*([^,)]+?)\s*(,\s*([^)]*?))?\)", re.S)


def bounds_in(path):
    text = path.read_text(encoding="utf-8", errors="replace")
    hits = CALL.findall(text)
    out = {}
    for _kind, _q, name, lo, hi, _rest, extra in hits:
        out.setdefault(name, (" ".join(lo.split()), " ".join(hi.split()), " ".join(extra.split())))
    return out, len(hits)


def winner(path):
    d = json.loads(path.read_text(encoding="utf-8"))
    for key in ("params", "best_params", "best", "value", "config", "winner"):
        if isinstance(d.get(key), dict):
            return d, d[key]
    return d, d


def num(text):
    """Print a numeric bound; a bound written as code is shown as a dash."""
    try:
        return fnum(float(text))
    except ValueError:
        print(f"   bound written as code, shown as a dash: {text[:70]}")
        return "---"


def esc(name):
    return "\\texttt{" + name.replace("_", "\\_") + "}"


def isnum(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def file_tt(name):
    return "\\texttt{" + name.replace("_", "\\_") + "}"


PARTS = {}
UNITS = ". A dash means that the search script does not declare the parameter or that the value is an on/off switch. The units are those of the scripts' parameter tables: conductances in $\\mu$S, currents in nA, times in s, lengths in m, and stiffness in N/m; scales, gains, and switches are dimensionless. "


for fam, (bounds_files, winners) in SEARCH.items():
    B = {}
    for name in bounds_files:
        p = SPINAL / name
        if not p.exists():
            print(f"  {fam}: bounds file not found: {name}")
            continue
        b, n = bounds_in(p)
        print(f"  {fam}: {name} has {n} suggest calls, {len(b)} names")
        for k, v in b.items():
            B.setdefault(k, v)
    W = [(head, rel, *winner(SPINAL / rel)) for head, rel in winners]
    for head, rel, d, prm in W:
        print(f"  {fam} {head}: " + " | ".join(f"{k}={str(d.get(k))[:60]}" for k in ("stage", "score", "study", "trial", "round", "scale", "aarl_net") if k in d)
              + f" | {len([1 for v in prm.values() if isnum(v)])} numeric values")
    order = [k for k in B if any(k in prm for _h, _r, _d, prm in W)]
    rest = [k for _h, _r, _d, prm in W for k in prm if k not in order]
    rest = list(dict.fromkeys(rest))
    rows = []
    for k in order + rest:
        if not any(isnum(prm.get(k)) for _h, _r, _d, prm in W):
            continue
        raw = B.get(k, EXTRA_BOUNDS.get(k, ("---", "---")))
        lo, hi = (num(raw[0]), num(raw[1]))
        vals = [fnum(prm[k]) if isnum(prm.get(k)) else "---" for _h, _r, _d, prm in W]
        rows.append([esc(k), lo, hi, *vals])
    heads = [w[0] for w in W]
    script = {"s3k": "\\texttt{\\_curriculum.py}", "w2lvar": "\\texttt{\\_curriculum\\_w2lvar.py}", "syn6": "\\texttt{\\_curriculum\\_syn6.py}"}[fam]
    PARTS[fam] = dict(rows=rows, script=script, sets=[(rel, d) for _h, rel, d, _p in W])
    if fam != "s3k":
        continue
    cap = (f"Search bounds and the saved tuned sets for {FAMILY_LABEL[fam]}. The bounds are those declared in {script}, the staged search behind the first tuned set"
           "; for the wean round of s3k only the drive scale has a fixed interval (0.05 to 0.40), and its other values are listed without bounds because that round searched windows around the values it inherited")
    cap += UNITS
    cap += "Tuned sets: " + "; ".join(f"{head} = {file_tt(rel)} (study {file_tt(str(d.get('study')))}, trial {d.get('trial')}, score ${d.get('score'):.4f}$)" for head, rel, d, _p in W) + "."
    table(f"tab:search_{fam}", cap, "lrr" + "r" * len(heads), ["Parameter", f"{heads[0]}: lower", f"{heads[0]}: upper", *heads], rows, size="\\scriptsize")


# W2Lvar and syn6 hold one tuned set each, so their tables stand side by side under one caption
PAIR = ("w2lvar", "syn6")
cap = (f"Search bounds and the saved tuned sets for {FAMILY_LABEL[PAIR[0]]} and {FAMILY_LABEL[PAIR[1]]}. The bounds are those declared in "
       f"{PARTS[PAIR[0]]['script']} and {PARTS[PAIR[1]]['script']}, the staged searches behind the first tuned sets; Lower and Upper are the bounds of that search")
cap += UNITS
cap += "Tuned sets: " + "; ".join(
    f"{FAMILY_LABEL[f]} = {file_tt(rel)} (study {file_tt(str(d.get('study')))}, trial {d.get('trial')}, score ${d.get('score'):.4f}$)"
    for f in PAIR for rel, d in PARTS[f]["sets"]) + (". In W2Lvar the searched values of \\texttt{rg\\_to\\_pf} and \\texttt{pf\\_to\\_mn} do not reach the built network "
                                                     "(Section~\\ref{sec:tuned}).")


def half(fam):
    out = ["\\begin{tabular}{@{}lrrr@{}}", "\\toprule", "\\multicolumn{4}{c}{\\textbf{" + FAMILY_LABEL[fam] + "}} \\\\",
           "Parameter & Lower & Upper & Tuned set \\\\", "\\midrule"]
    out += [" & ".join(r) + " \\\\" for r in PARTS[fam]["rows"]]
    out += ["\\bottomrule", "\\end{tabular}"]
    return out


start = len(L)
L.append("\\begin{table}[!ht]\n\\centering")
L.append("\\caption{" + cap + "}\n\\label{tab:search_pair}\\small")
L.append("\n".join(half(PAIR[0])) + "\\hfill\n" + "\n".join(half(PAIR[1])))
L.append("\\end{table}\n")
OUT.with_name("FSA_tab_search_pair.tex").write_text("\n".join(L[start:]) + "\n", encoding="utf-8")

# ---------------------------------------------------------------- persistent-sodium current of the rhythm generator (params.NAP; gate equations of sns_toolbox/backends.py)
NAP = dict(g_ion=12.0, e_ion=8.0, k_m=1.0, slope_m=0.8, e_m=2.0, k_h=1.0, slope_h=-2.0, e_h=3.5, tau_max_h=0.35)


def a_inf(v):   # instantaneous gate: 1 / (1 + k_a exp(slope_a (e_a - V)))
    return 1.0 / (1.0 + NAP["k_m"] * math.exp(NAP["slope_m"] * (NAP["e_m"] - v)))


def h_inf(v):   # steady value of the slow gate
    return 1.0 / (1.0 + NAP["k_h"] * math.exp(NAP["slope_h"] * (NAP["e_h"] - v)))


def dIdV(v, h=1.0):    # dI/dV at a frozen gate, in uS, of I = g_ion a(V) h (E - V)
    a = a_inf(v)
    return NAP["g_ion"] * h * (NAP["slope_m"] * a * (1 - a) * (NAP["e_ion"] - v) - a)


def g_eff(v, h=1.0):   # effective membrane conductance G_m - dI/dV in uS: the current enters the membrane equation with a positive sign
    return GM - dIdV(v, h)


lo, hi = 2.0, 5.0                       # dI/dV is positive at 2 mV and negative at 5 mV
for _ in range(80):
    mid = 0.5 * (lo + hi)
    lo, hi = (mid, hi) if dIdV(mid) > 0 else (lo, mid)
v_zero = 0.5 * (lo + hi)                # where dI/dV is zero
lo, hi = 0.0, v_zero                    # dI/dV is above G_m at 0 mV and zero at v_zero: G_eff crosses zero in between
for _ in range(80):
    mid = 0.5 * (lo + hi)
    lo, hi = (mid, hi) if g_eff(mid) < 0 else (lo, mid)
v_effzero = 0.5 * (lo + hi)             # where the effective membrane conductance is zero
_grid = np.linspace(0.0, v_zero, 20001)
_vmin = float(_grid[int(np.argmin([g_eff(v) for v in _grid]))])
geff_min, geff_max = g_eff(_vmin), g_eff(NAP["e_ion"])
nap_rows = []
for v in sorted((0.0, 1.0, 2.0, 3.0, v_effzero, v_zero, 4.0, 5.0, 6.0, 7.0, 8.0)):
    special = min(abs(v - v_effzero), abs(v - v_zero)) < 1e-9
    nap_rows.append([f"{v:.4f}" if special else f"{v:.1f}", f"{a_inf(v):.4f}", f"{h_inf(v):.4f}",
                     f"${dIdV(v, 1.0):+.4f}$", f"${dIdV(v, 0.5):+.4f}$", f"${g_eff(v, 1.0):+.4f}$"])
table("tab:nap", "The persistent-sodium current of the rhythm generator, from \\texttt{params.py} (table \\texttt{NAP}) and the gate equations of SNS-Toolbox: $I=g_{\\mathrm{ion}}\\,a_\\infty(V)\\,h\\,(E-V)$ with $a_\\infty(V)=1/\\left(1+e^{\\,0.8\\,(2.0-V)}\\right)$ and $h_\\infty(V)=1/\\left(1+e^{\\,-2.0\\,(3.5-V)}\\right)$, voltages in mV. The last three columns are in $\\mu$S: the small-signal conductance $dI/dV$ of the current at a frozen gate, and the effective membrane conductance $G_m-dI/dV$ of a rhythm-generator neuron with the current included. The current enters the membrane equation with a positive sign, so a positive slope of the current reduces the damping. A negative value in the last column is a regenerative element, which a passive RC network cannot have. The rows printed to four decimals are the two voltages where $dI/dV$ and then $G_m-dI/dV$ pass through zero.", "rrrrrr",
      ["$V$ (mV)", "$a_\\infty$", "$h_\\infty$", "$dI/dV$, $h=1$", "$dI/dV$, $h=0.5$", "$G_m-dI/dV$, $h=1$"], nap_rows, size="\\footnotesize")
print(f"persistent sodium: dI/dV crosses zero at V = {v_zero:.4f} mV; effective conductance G_m - dI/dV crosses zero at V = {v_effzero:.4f} mV; "
      f"most negative {geff_min:.4f} uS near {_vmin:.4f} mV; largest {geff_max:.4f} uS at V = E = {NAP['e_ion']:.1f} mV; "
      f"Euler monotone limit C/dt = {0.050 / DT:.1f} uS and alternating limit 2C/dt = {0.100 / DT:.1f} uS for the 50 nF membrane at 2 ms")

# ---------------------------------------------------------------- rhythm generator -> pattern formation -> motor neuron -> activation, stack defaults
G1, G2, E = 2.4, 2.0, E_EXC              # params.G rg_to_pf and pf_to_mn; excitatory reversal potential
V_PF, V_MN = 2.5, 4.0                    # operating point: PF cell at half scale, motor neuron with no bias
s_pf, s_mn = V_PF / R, V_MN / R
s_rg = V_PF * GM / (G1 * (E - V_PF))     # the RG synapse alone holds the PF cell at V_PF: G_m V_PF = G1 s_rg (E - V_PF)
V_RG = s_rg * R
assert abs(G1 * s_rg * (E - V_PF) / GM - V_PF) < 1e-12
assert abs(G2 * s_pf * E / (GM + G2 * s_pf) - V_MN) < 1e-12
K1, K2 = G1 / R * (E - V_PF), G2 / R * (E - V_MN)
GEFF_PF, GEFF_MN = GM + G1 * s_rg, GM + G2 * s_pf
C_PF, C_MN = 0.080 * GM, 0.030 * GM
TAU_PF, TAU_MN = C_PF / GEFF_PF, C_MN / GEFF_MN
ACT_TAU = 0.010 * (0.5 + 1.5 * V_MN / R)  # muscle activation, command above activation: tau_act (0.5 + 1.5 a), tau_act = 0.01 s in the model file
# The compiled PF cells do not all carry the builder default of 80 ms: build_network.py takes each cell's time constant
# from TAU["pf"] times a factor of PF_SHAPE (params.py).
_m = re.search(r"PF_SHAPE\s*=\s*dict\((.*)\)", (SPINAL / "params.py").read_text(encoding="utf-8", errors="replace"))
PF_SHAPE = re.findall(r'(\w+)\s*=\s*\(\s*([0-9.]+)', _m.group(1))   # params.py writes the keys without quotes: dict(E1=(0.6, 0.7), ...)
assert len(PF_SHAPE) == 4, PF_SHAPE


def lag_c(f, tau):
    return math.degrees(math.atan(2 * math.pi * f * tau))


def chain_sim(f, n=3000):
    """Euler, 2 ms, input sampled at t_n: the linearized PF and MN stages driven by a small sine on the RG voltage."""
    v_pf = v_mn = 0.0
    obs_pf, obs_mn, time = [], [], []
    for step in range(n):
        u = 0.01 * math.sin(2 * math.pi * f * step * DT)          # input sampled at t_n
        v_pf_new = v_pf + DT * (-GEFF_PF * v_pf + K1 * u) / C_PF   # updated first
        v_mn = v_mn + DT * (-GEFF_MN * v_mn + K2 * v_pf) / C_MN    # reads the PF voltage of the previous update, as SNS-Toolbox does
        v_pf = v_pf_new
        obs_pf.append(v_pf); obs_mn.append(v_mn); time.append((step + 1) * DT)
    time = np.array(time)
    A = np.column_stack((np.ones(n - 1000), np.sin(2 * math.pi * f * time[1000:]), np.cos(2 * math.pi * f * time[1000:])))
    k_pf = np.linalg.lstsq(A, np.array(obs_pf)[1000:], rcond=None)[0]
    k_mn = np.linalg.lstsq(A, np.array(obs_mn)[1000:], rcond=None)[0]
    return (-math.degrees(math.atan2(k_pf[2], k_pf[1])), math.hypot(k_pf[1], k_pf[2]) / 0.01,
            -math.degrees(math.atan2(k_mn[2], k_mn[1])), math.hypot(k_mn[1], k_mn[2]) / 0.01)


chain_rows = [
    ["Operating point: RG, PF, and MN voltages (mV)", f"{V_RG:.4f}, {V_PF:.4f}, {V_MN:.4f}"],
    ["Synapse fractions at the operating point", f"RG $\\rightarrow$ PF {s_rg:.4f}; PF $\\rightarrow$ MN {s_pf:.4f}"],
    ["Transconductance of each synapse ($\\mu$S)", f"$k_1$ {K1:.4f}; $k_2$ {K2:.4f}"],
    ["Effective conductance of PF cell and MN ($\\mu$S)", f"{GEFF_PF:.4f}; {GEFF_MN:.4f}"],
    ["Time constants (ms): builder default $\\to$ at the operating point", f"PF 80 $\\to$ {TAU_PF * 1e3:.4f}; MN 30 $\\to$ {TAU_MN * 1e3:.4f}"],
    ["Builder default of the PF cell times \\texttt{PF\\_SHAPE} (ms)", "; ".join(f"{k} {C_PF / GM * float(x) * 1e3:.0f}" for k, x in PF_SHAPE)],
    ["DC gain of each stage and of the chain", f"{K1 / GEFF_PF:.4f}; {K2 / GEFF_MN:.4f}; product {(K1 / GEFF_PF) * (K2 / GEFF_MN):.4f}"],
    ["Elmore sum of the two stages (ms)", f"{(TAU_PF + TAU_MN) * 1e3:.4f}"],
]
for name, f in (("f_1", F1), ("f_d", FD)):
    c1, c2 = lag_c(f, TAU_PF), lag_c(f, TAU_MN)
    d1, d2 = lag_gain(f, TAU_PF)[0], lag_gain(f, TAU_MN)[0]
    sp, gp, sm, gm_ = chain_sim(f)
    assert abs(sp - d1) < 0.02 and abs(sm - (d1 + d2)) < 0.02, (f, sp, d1, sm, d1 + d2)
    chain_rows += [[f"Lag at ${name}$ = {f:.4f} Hz: PF, then MN (continuous)", f"{c1:.3f}$^\\circ$; {c1 + c2:.3f}$^\\circ$"],
                      [f"Lag at ${name}$: PF, then MN (Euler 2 ms, one update of latency each)", f"{d1:.3f}$^\\circ$; {d1 + d2:.3f}$^\\circ$"],
                      [f"Lag at ${name}$ measured by Euler simulation", f"{sp:.3f}$^\\circ$; {sm:.3f}$^\\circ$"],
                      [f"Gain at ${name}$: PF, then MN (simulated)", f"{gp:.4f}; {gm_:.4f}"]]
chain_rows += [["Time constant of the muscle activation stage at this operating point (ms)", f"{ACT_TAU * 1e3:.2f}"],
                  ["Lag of the activation stage at $f_1$ / $f_d$", f"{lag_c(F1, ACT_TAU):.3f}$^\\circ$ / {lag_c(FD, ACT_TAU):.3f}$^\\circ$"]]
table("tab:rgchain", "Transfer function from the rhythm generator to the motor neuron for the default conductances of the stack (\\texttt{rg\\_to\\_pf} $2.4\\,\\mu$S, \\texttt{pf\\_to\\_mn} $2.0\\,\\mu$S), linearized at a stated operating point. Each stage is a first-order low-pass: Equation~\\eqref{eq:stage}. The simulation rows integrate the two linearized stages with Euler's method at 2 ms.", "p{8.6cm}l",
      ["Quantity", "Value"], chain_rows, size="\\footnotesize")
print(f"RG chain: operating point RG {V_RG:.4f} PF {V_PF} MN {V_MN} mV | k1 {K1:.4f} k2 {K2:.4f} | tau PF {TAU_PF * 1e3:.4f} MN {TAU_MN * 1e3:.4f} ms | "
      f"DC gain {(K1 / GEFF_PF) * (K2 / GEFF_MN):.4f} | lags f1 PF {lag_gain(F1, TAU_PF)[0]:.3f} MN {lag_gain(F1, TAU_PF)[0] + lag_gain(F1, TAU_MN)[0]:.3f} | "
      f"fd PF {lag_gain(FD, TAU_PF)[0]:.3f} MN {lag_gain(FD, TAU_PF)[0] + lag_gain(FD, TAU_MN)[0]:.3f} | act tau {ACT_TAU * 1e3:.2f} ms")

# ---------------------------------------------------------------- reversal potentials, operating ranges, and the persistent-sodium channel
# Voltages in mV, each source at its own resting potential.  The model's values are read from params.py,
# build_network.py, and w2l_cpg/build_w2l_net.py; the native values from two AnimatLab exports of the W2L model in
# the repository; the toolbox defaults from the installed toolbox.  The values of Szczecinski, Hunt, and Quinn
# (2017; Appendix 7.1 and 7.2, manuscript pages 22 and 23, and page 16 for the -40 mV synapses) are quoted.
def _found(text, pattern, flags=re.M):
    hit = re.search(pattern, text, flags)
    assert hit, pattern
    return hit


def _mv(x, signed=False):
    """A voltage for the table; a sign or a decimal point puts it in math mode."""
    s = f"{x:+g}" if signed else f"{x:g}"
    return s if s.isdigit() else f"${s}$"


def _nap_current(p, v):
    """Persistent-sodium current in nA with both gates at their steady values for the voltage v (the gates of a_inf and h_inf)."""
    a = 1.0 / (1.0 + p["k_m"] * math.exp(p["slope_m"] * (p["e_m"] - v)))
    h = 1.0 / (1.0 + p["k_h"] * math.exp(p["slope_h"] * (p["e_h"] - v)))
    return p["g_ion"] * a * h * (p["e_ion"] - v)


def _nap_text(p, top):
    return (f"Sodium channel: reversal {_mv(p['e_ion'])}; activation midpoint {_mv(p['e_m'])}; "
            f"inactivation midpoint {_mv(p['e_h'])}. Current {_nap_current(p, 0.0):.1f} nA at rest "
            f"and {_nap_current(p, top):.1f} nA at {_mv(top)} mV, the top of the range")


def _nap_block(txt):
    return {k: float(v) for k, v in re.findall(r"(\w+)\s*=\s*(-?[0-9.]+)",
            _found(txt, r"^NAP = dict\((.*?)^\)", re.M | re.S).group(1))}


_params_txt = (SPINAL / "params.py").read_text(encoding="utf-8", errors="replace")
_build_txt = (SPINAL / "build_network.py").read_text(encoding="utf-8", errors="replace")
_w2l_txt = (SPINAL / "w2l_cpg" / "build_w2l_net.py").read_text(encoding="utf-8", errors="replace")
MODEL = dict(
    rest=0.0,        # build_network.py, _neu: resting_potential=0.0 for every neuron
    e_hi=float(_found(_params_txt, r"^E_HI\s*=\s*([0-9.]+)").group(1)),
    e_exc=float(_found(_build_txt, r"^E_REV_EXC\s*=\s*([0-9.]+)").group(1)))
assert _found(_build_txt, r"^E_REV_INH\s*=\s*(-E_HI)\s").group(1) == "-E_HI"     # the negative of the full-activation voltage
_window = _found(_build_txt, r"^SYN_E_LO,\s*SYN_E_HI\s*=\s*([0-9.]+),\s*(\w+)")
MODEL["e_lo"], MODEL["e_inh"] = float(_window.group(1)), -MODEL["e_hi"]
assert _window.group(2) == "E_HI" and _found(_build_txt, r"resting_potential=0\.0, bias=0\.0\)")
MODEL["nap"] = _nap_block(_params_txt)
assert MODEL["nap"] == NAP and (MODEL["e_exc"], MODEL["e_inh"], MODEL["e_hi"]) == (E_EXC, E_INH, R), MODEL
# the W2L port carries the same synapse constants and the same sodium channel; only tau_max_h differs there
assert _found(_w2l_txt, r"^E_HI\s*=\s*([0-9.]+)").group(1) == f"{MODEL['e_hi']:.1f}"
assert _found(_w2l_txt, r"^E_REV_EXC\s*=\s*([0-9.]+)").group(1) == f"{MODEL['e_exc']:.1f}"
assert _found(_w2l_txt, r"^E_REV_INH\s*=\s*(-E_HI)").group(1) == "-E_HI"
_w2l_nap = _nap_block(_w2l_txt)
assert ({k: v for k, v in _w2l_nap.items() if k != "tau_max_h"}
        == {k: v for k, v in MODEL["nap"].items() if k != "tau_max_h"}), _w2l_nap


def _asim(path):
    """What an AnimatLab export (.asim XML) states about voltages: the resting potentials and tonic stimuli of its
    neurons; for every link made by a nonspiking chemical synapse the reversal potential, the presynaptic range of
    its synapse type, and the resting potential of the cell it drives; and the calcium-type persistent current of
    its neurons (conductance, both gates) with the reversal potential the file stores for it."""
    root = ET.parse(path).getroot()

    def _t(el, tag):
        c = el.find(tag)
        return None if c is None or c.text is None else c.text.strip()

    def _f(el, tag):
        return float(_t(el, tag) or 0.0)

    cells, rest, tonic, ca_cells, skipped = {}, Counter(), Counter(), {}, Counter()
    for n in root.iter("Neuron"):
        cells[_t(n, "ID")] = n
        rest[_f(n, "RestingPot")] += 1
        tonic[_f(n, "TonicStimulus")] += 1
        if _f(n, "GMaxCa") > 0:
            act, dea = n.find("CaActivation"), n.find("CaDeactivation")
            key = (_f(n, "GMaxCa"), _f(act, "MidPoint"), _f(act, "Slope"), _f(act, "TimeConstant"),
                   _f(dea, "MidPoint"), _f(dea, "Slope"), _f(dea, "TimeConstant"))
            ca_cells.setdefault(key, []).append(_t(n, "Name"))
    types = {_t(s, "ID"): s for s in root.iter("SynapseType")}
    links = []
    for c in root.iter("Connexion"):
        syn, target = types.get(_t(c, "SynapseTypeID")), cells.get(_t(c, "TargetID"))
        if target is None or syn is None:
            skipped["link without a neuron as its target" if target is None else "link without a synapse type"] += 1
            continue
        if _t(syn, "Type") != "NonSpikingChemical":
            skipped[_t(syn, "Type")] += 1
            continue
        links.append((_f(syn, "Equil"), _f(syn, "ThreshV"), _f(syn, "SaturateV"), _f(target, "RestingPot")))
    reversal = sorted(set(float(x) for x in re.findall(r"<CaEquilPot>\s*([-0-9.eE+]+)\s*</CaEquilPot>",
                                                       path.read_text(encoding="utf-8", errors="replace"))))
    return rest, tonic, ca_cells, reversal, links, skipped


def _native_row(label, path):
    if not path.is_file():
        print("native export not found:", path)
        return [label, "file not found", "--", "--", "--", "--"]
    rest, tonic, ca_cells, ca_reversal, links, skipped = _asim(path)
    main_rest = rest.most_common(1)[0][0]
    assert len(ca_reversal) == 1 and links, (ca_reversal, len(links))

    def reversals(sign):
        by_e = {}
        for e, _lo, _hi, r in links:
            if (e - r) * sign > 0:
                by_e.setdefault(e, Counter())[r] += 1
        out = []
        for e in sorted(by_e, reverse=sign > 0):
            order = sorted(by_e[e].items(), key=lambda kv: (kv[0] != main_rest, -kv[1]))
            parts = [f"{_mv(e - r, True)}" if r == main_rest else f"{_mv(e - r, True)} onto the {_mv(r)} mV cells"
                     for r, _n in order]
            out.append(f"{_mv(e)} ({'; '.join(parts)})")
        return ", ".join(out) or "--"

    home = Counter((lo, hi) for e, lo, hi, r in links if r == main_rest)
    items = sorted(home.items(), key=lambda kv: (-kv[1], kv[0]))
    parts = [f"{_mv(lo)} to {_mv(hi)} ({n})" for (lo, hi), n in items[:2]]
    if len(items) > 2:
        parts.append(f"{len(items) - 2} other ranges ({sum(n for _w, n in items[2:])})")
    span = "; ".join(parts)
    rg = [k for k, names in ca_cells.items() if any(re.search(r"\bRG (ext|flx)$", nm) for nm in names)]
    assert len(rg) == 1, sorted(ca_cells)
    g, e_a, _s_a, _t_a, e_h, _s_h, t_h = rg[0]
    n_other = sum(len(v) for v in ca_cells.values()) - len(ca_cells[rg[0]])
    current = (f"Calcium-type current: reversal {_mv(ca_reversal[0])} ({_mv(ca_reversal[0] - main_rest, True)}); "
               f"activation midpoint {_mv(e_a)} ({_mv(e_a - main_rest, True)}); slow gate with midpoint "
               f"{_mv(e_h)} ({'at rest' if e_h == main_rest else _mv(e_h - main_rest, True) + ' from rest'}) and "
               f"time constant {t_h:g} ms; conductance {g:g} $\\mu$S; a variant on {n_other} other cells")
    print(f"native export {path.name}: graded links {len(links)}; other links {dict(skipped)}; "
          f"calcium reversal {ca_reversal}; cells with a persistent current {sum(len(v) for v in ca_cells.values())}")
    drive = ("; no tonic stimulus" if set(tonic) == {0.0}
             else "; tonic stimulus " + ", ".join(f"{v:g} on {n} neurons" for v, n in sorted(tonic.items())))
    return [label, "; ".join(f"{_mv(r)} ({n} cells)" for r, n in rest.most_common()) + drive,
            span, reversals(1), reversals(-1), current]


def _toolbox_folder():
    if _args.toolbox:
        return _args.toolbox
    spec = importlib.util.find_spec("sns_toolbox")
    if spec is not None and spec.origin:
        return Path(spec.origin).parent
    here = Path(sys.executable).resolve().parent      # the myo environment beside this interpreter, if there is one
    for cand in (here / "envs" / "myo", here.parent / "envs" / "myo"):
        if (cand / "Lib" / "site-packages" / "sns_toolbox" / "neurons.py").is_file():
            return cand / "Lib" / "site-packages" / "sns_toolbox"
    return None


_tb = _toolbox_folder()
if _tb is None:
    sys.exit("the sns_toolbox package was not found: pass --toolbox <folder>, the folder that holds neurons.py")
_nx = (_tb / "neurons.py").read_text(encoding="utf-8", errors="replace")
_cx = (_tb / "connections.py").read_text(encoding="utf-8", errors="replace")
_vers = re.search(r"-(\d+\.\d+\.\d+)", " ".join(p.name for p in _tb.parent.glob("sns_toolbox-*")))
TB = dict(
    version=_vers.group(1) if _vers else "version not read",
    rest=float(_found(_nx, r"resting_potential:\s*float\s*=\s*([-0-9.]+)").group(1)),
    syn={k: float(v) for k, v in re.findall(r"(\w+):\s*float\s*=\s*([-0-9.]+)",
         _cx.split("class NonSpikingSynapse", 1)[1].split("**kwargs", 1)[0])},
    nap={k: float(v) for k, v in re.findall(r"if (\w+) is None:\s+\1 = np\.array\(\[([-0-9.eE+]+)\]\)",
         _nx.split("class NonSpikingNeuronWithPersistentSodiumChannel", 1)[1][:3000])})
assert set(TB["nap"]) == set(NAP) and {"reversal_potential", "e_lo", "e_hi"} <= set(TB["syn"]), TB

MODELS = _args.models or SPINAL.resolve().parents[2] / "Neuromechanical_Models"
SZCZ = dict(rest=-60.0, hc_g=1.0, hc_e=50.0, hc_em=-40.0, hc_eh=-60.0)     # quoted, Appendix 7.1 (manuscript page 22)
# the default channel of the toolbox carries the reversal and the gate midpoints of that half-center neuron, stated
# from its resting potential
assert (TB["nap"]["e_ion"], TB["nap"]["e_m"], TB["nap"]["e_h"]) == (
    SZCZ["hc_e"] - SZCZ["rest"], SZCZ["hc_em"] - SZCZ["rest"], SZCZ["hc_eh"] - SZCZ["rest"]), TB["nap"]
assert TB["syn"]["e_hi"] - TB["syn"]["e_lo"] == 20.0 and SZCZ["hc_em"] - SZCZ["rest"] == 20.0
_RR = ">{\\raggedright\\arraybackslash}"
pot_rows = [
    [f"SNS-Toolbox {TB['version']}, defaults (\\texttt{{neurons.py}}, \\texttt{{connections.py}})",
     _mv(TB["rest"]), f"{_mv(TB['syn']['e_lo'])} to {_mv(TB['syn']['e_hi'])}", _mv(TB["syn"]["reversal_potential"]), "--",
     _nap_text(TB["nap"], TB["syn"]["e_hi"])],
    ["Szczecinski, Hunt, and Quinn (2017), Appendix 7.1 and 7.2 (quoted)",
     _mv(SZCZ["rest"]), f"{_mv(-60.0)} to {_mv(-40.0)} unless stated; {_mv(-70.0)} to {_mv(-30.0)} for two connection types",
     f"{_mv(-40.0)} ({_mv(20.0, True)}), {_mv(-20.0)} ({_mv(40.0, True)}), 0 ({_mv(60.0, True)}), {_mv(300.0)} ({_mv(360.0, True)})",
     f"{_mv(-100.0)} ({_mv(-40.0, True)}); {_mv(-61.0)} ({_mv(-21.0, True)} onto a cell resting at {_mv(-40.0)} mV)",
     f"Half-center neurons: conductance {_mv(SZCZ['hc_g'])} $\\mu$S; reversal {_mv(SZCZ['hc_e'])} "
     f"({_mv(SZCZ['hc_e'] - SZCZ['rest'], True)}); activation midpoint {_mv(SZCZ['hc_em'])} "
     f"({_mv(SZCZ['hc_em'] - SZCZ['rest'], True)}); inactivation midpoint {_mv(SZCZ['hc_eh'])} (at rest)"],
]
pot_rows.append(_native_row("Native W2L in AnimatLab, \\texttt{BilateralRG} export, the source of the port of Section~\\ref{sec:cond}",
                            MODELS / "Walker_2_Layer_CPG_BilateralRG" / "Walker_2_Layer_CPG_BilateralRG_Standalone_modern.asim"))
pot_rows.append(_native_row("Native W2L in AnimatLab, 108-cell export",
                            MODELS / "W2L_VirtualWalker_Newer_20261031" / "W2L_VirtualWalker_Newer_Standalone.asim"))
pot_rows.append(["The model of this note: s3k, W2Lvar, syn6, and the W2L port (\\texttt{params.py}, \\texttt{build\\_network.py})",
                 _mv(MODEL["rest"]), f"{_mv(MODEL['e_lo'])} to {_mv(MODEL['e_hi'])}", _mv(MODEL["e_exc"]), _mv(MODEL["e_inh"]),
                 _nap_text(MODEL["nap"], MODEL["e_hi"])])
table("tab:potentials", "Reversal potentials and operating ranges of the model of this note and of its sources, in mV at the resting potential of each source. A number in parentheses is a difference from the resting potential, except in the second column, where it is a number of cells, and in the third, where it is a number of links. The native rows are read from two AnimatLab exports of the W2L model in the repository, \\texttt{Walker\\_2\\_Layer\\_CPG\\_BilateralRG\\_Standalone\\_modern.asim}, the export that the port of Section~\\ref{sec:cond} was corrected against, and \\texttt{W2L\\_VirtualWalker\\_Newer\\_Standalone.asim}; their operating ranges count the links onto the cells at the most common resting potential. The last column holds the persistent current of the rhythm generator; for the native rows it is the calcium-type current of AnimatLab, for which no current is computed. The row of Szczecinski, Hunt, and Quinn (2017, \\emph{Biological Cybernetics}, doi:10.1007/s00422-017-0711-4) quotes Appendix 7.1 and 7.2 of that paper. A dash means that no value is stated or quoted.",
      f"{_RR}p{{2.7cm}}{_RR}p{{1.7cm}}{_RR}p{{2.2cm}}{_RR}p{{2.6cm}}{_RR}p{{2.0cm}}{_RR}p{{3.4cm}}",
      ["Source", "Resting potential", "Operating range of a synapse", "Reversal potentials above rest",
       "Reversal potentials below rest", "Persistent current of the rhythm generator"], pot_rows, size="\\scriptsize", colsep="3")
print("potentials:", {k: (MODEL[k] if k != "nap" else "params.NAP") for k in MODEL}, "| toolbox", _tb, TB["version"],
      TB["syn"], "| sodium current at rest and at the top of the range (nA): model",
      round(_nap_current(MODEL["nap"], 0.0), 3), round(_nap_current(MODEL["nap"], MODEL["e_hi"]), 3),
      "toolbox", round(_nap_current(TB["nap"], 0.0), 3), round(_nap_current(TB["nap"], TB["syn"]["e_hi"]), 3))
print("conductance ratio model over toolbox", round(MODEL["nap"]["g_ion"] / TB["nap"]["g_ion"], 3),
      "| reversal ratio toolbox over model", round(TB["nap"]["e_ion"] / MODEL["nap"]["e_ion"], 3),
      "| quoted half-center neuron of Szczecinski, Hunt, and Quinn (2017) from rest:",
      SZCZ["hc_e"] - SZCZ["rest"], SZCZ["hc_em"] - SZCZ["rest"], SZCZ["hc_eh"] - SZCZ["rest"])

OUT.write_text("\n".join(L) + "\n", encoding="utf-8")
print("written:", OUT, "| tables:", "\n".join(L).count("\\begin{table}"))
print(f"encoder release below 5 mV after a 20 nA pulse: {enc_release * 1e3:.4f} ms | pool final voltage {v_star:.6f} mV | tau_eff {0.030 / (GM + g_syn) * 1e3:.4f} ms")
print("Renshaw loop: bias", round(I1, 5), "| RC", round(V2, 6), "| eigen", np.round(ev, 4).tolist(), "| L", round(Lg, 5), "| dc", (1 / GM, round(dc_frozen, 5), round(dc_closed, 5)),
      "| sim", (round(sim[0] * 1e3, 3), round(sim[1] * 1e3, 3), round(sim[2], 2), round(sim[3], 3)), "| lin", (round(t_zero * 1e3, 3), round(t_min * 1e3, 3), round(x_min * 1e3, 2)))
