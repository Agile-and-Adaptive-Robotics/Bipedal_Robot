"""Phase response of the deafferented network to a 20 ms pulse at each phase of the cycle.

    D:\\Anaconda\\envs\\myo\\python.exe prc.py <timing jsonl> <trial number or base> <output file> [amplitudes nA] [targets]

A pulse goes into both cells of one pair (rhythm cells, knee pattern cells, or hip pattern cells of the right leg) at
phases 0 to 90 % in steps of 10 %. For the pulsed pair's extensor and for the extensor rhythm cell the shift of the
first and of the second onset after the pulse is measured against the unperturbed onsets, in percent of the cycle;
positive = earlier. The second shift tells whether a shift persists or the layers lock again.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
ARGV = sys.argv[:]
sys.argv = [sys.argv[0], "prc", "1", "1"]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tune_timing as T  # noqa: E402

T.build_worker()
c, u, K = T.K["c"], T.K["u"], T.K
names = list(K["names"])
if ARGV[2] == "base":
    ones = dict(hip_gc=1., hip_ghyp=1., knee_gc=1., knee_ghyp=1., rect_hipf=1., rect_kneee=1., rect_rf=1., ham_kneef=1., ham_hipe=1., ham_mn=1.,
                gas_kneef=1., gas_mn=1., pair_inh=1., kneee_vas=1., hipf_iliacus=1., ank_gc=1., ank_ghyp=1., ank_pf_mn=1., ank_df_mn=1.,
                hip_nap=0., knee_nap=0., ank_nap=0., nap_tau=.5, nap_eb=2., rgf_rect=0., rge_ham=0., kneef_bifemsh=1., kneee_ham=0., kneee_glut=0.)
    label = "base network"
else:
    rows = {r["number"]: r for r in (json.loads(x) for x in Path(ARGV[1]).read_text(encoding="utf-8").splitlines() if x.strip())}
    ones = rows[int(ARGV[2])]["params"]
    label = f"design trial {ARGV[2]}"
amps = [float(x) for x in (ARGV[4] if len(ARGV) > 4 else "1,2").split(",")]
PAIRS = {"rhythm": ("RG_E_r", "RG_F_r"), "knee": ("PF_KNEE-E_r", "PF_KNEE-F_r"), "hip": ("PF_HIP-E_r", "PF_HIP-F_r")}
targets = (ARGV[5] if len(ARGV) > 5 else "rhythm,knee,hip").split(",")
T.apply(ones)
RG = names.index("RG_E_r")


def run(nsteps, pulse=None):
    """Step nsteps; pulse = (cell indices, amplitude in nA, first step, last step)."""
    for k in range(nsteps):
        if pulse is not None and pulse[2] <= k < pulse[3]:
            c.c.i_b[pulse[0]] = pulse[4] + pulse[1]
        c.forward(u)
        if pulse is not None and k == pulse[3] - 1:
            c.c.i_b[pulse[0]] = pulse[4]


def onsets(cell, thr, t_from, count):
    """Onset times of one cell after t_from seconds; steps the network from where it is."""
    out, v = [], None
    for k in range(9000):
        c.forward(u)
        t = (k + 1) * .002 + t_from
        x = float(c.V[cell])
        if v is not None and v <= thr < x:
            out.append(t)
            if len(out) >= count:
                return out
        v = x
    return out


def threshold(cell):
    """Mid-range voltage of one cell over three seconds of free running from the settled state."""
    T.restore()
    lo, hi = 1e9, -1e9
    for _ in range(3000):
        c.forward(u)
        x = float(c.V[cell])
        lo, hi = min(lo, x), max(hi, x)
    return (lo + hi) / 2.


lines = []
for target in targets:
    pulse_cells = np.array([names.index(x) for x in PAIRS[target]], int)
    bias = c.c.i_b[pulse_cells].copy()
    watch = {"pulsed pair": names.index(PAIRS[target][0]), "rhythm": RG}
    thr = {k: threshold(v) for k, v in watch.items()}
    T.restore()
    c.c.i_b[pulse_cells] = bias
    ref = {}
    for k, v in watch.items():
        T.restore()
        o = onsets(v, thr[k], 0., 5)
        if len(o) < 5:
            print(label, target, k, ": no regular rhythm", o)
            sys.exit(1)
        ref[k] = o
    Tp = float(np.mean(np.diff(ref["rhythm"])))
    lines.append(f"\n{label}; pulse into the {target} pair; cycle {Tp:.3f} s; rhythm onsets {np.round(ref['rhythm'][:3], 3).tolist()}; "
                 f"pulsed pair onsets {np.round(ref['pulsed pair'][:3], 3).tolist()}")
    for amp in amps:
        res = {k: [] for k in watch}
        for ph in range(0, 100, 10):
            T.restore()
            k0 = int(round((ref["rhythm"][1] + ph / 100. * Tp) / .002))
            run(k0 + 10, (pulse_cells, amp, k0, k0 + 10, bias))
            t_end = (k0 + 10) * .002
            # one pass after the pulse, recording both watched cells; onsets are read from the record
            rec = np.empty((6000, len(watch)))
            wcells = list(watch.values())
            for j in range(6000):
                c.forward(u)
                rec[j] = c.V[wcells]
            tt = t_end + (np.arange(6000) + 1) * .002
            got = {}
            for col, (k, v) in enumerate(watch.items()):
                o = ref[k]
                exp1 = o[0] + Tp * float(np.ceil((t_end - o[0]) / Tp - 1e-6))
                x = rec[:, col]
                f = tt[np.flatnonzero((x[:-1] <= thr[k]) & (x[1:] > thr[k])) + 1]
                s1 = 100. * (f[0] - exp1) / Tp if len(f) > 0 else float("nan")
                s2 = 100. * (f[1] - exp1 - Tp) / Tp if len(f) > 1 else float("nan")
                got[k] = (s1, s2)
            for k in watch:
                res[k].append(got[k])
        for k in watch:
            lines.append(f"pulse {amp:.1f} nA, {k:11s}, first onset shift %:  " + " ".join(f"{a[0]:6.1f}" for a in res[k]))
            lines.append(f"pulse {amp:.1f} nA, {k:11s}, second onset shift %: " + " ".join(f"{a[1]:6.1f}" for a in res[k]))
    lines.append("phase %:                      " + " ".join(f"{x:6d}" for x in range(0, 100, 10)))
text = "\n".join(lines)
Path(ARGV[3]).write_text(text + "\n", encoding="utf-8")
print(text)
