"""The pattern pair's own rhythm (no rhythm-cell input) versus its mutual inhibition, with and without the persistent-sodium current.

    D:\Anaconda\envs\myo\python.exe pf_free.py [endo]
"""
import json
import sys
import time

sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
from compile_network import *  # noqa: F401,F403,E402
import numpy as np

ENDO = len(sys.argv) > 1 and sys.argv[1] == "endo"
n, m, d = build(contra_fraction=.5, stage=1, hip_input=0.)
c = n.compiled
u = n.make_inputs()
u[n.ports["DRIVE"]] = 2.5
for ph in ("F", "E"):
    for side in ("l", "r"):
        u[n.ports[f"HUNT_INIT_{ph}_{side}"]] = 1.2


def eid(a, b):
    e = np.flatnonzero((c.pre == n.idx[a]) & (c.post == n.idx[b]))
    assert len(e) == 1, (a, b, e)
    return int(e[0])


e, f, ie, if_ = "PF_KNEE-E_r", "PF_KNEE-F_r", "PF_IN_KNEE-E_r", "PF_IN_KNEE-F_r"
gc = [eid("RG_E_r", e), eid("RG_F_r", f)]
gh = [eid(f, if_), eid(if_, e), eid(e, ie), eid(ie, f)]
base = c.gmax[gc + gh].copy()
if ENDO:
    src = n.idx["RG_E_r"]
    for key in [x for x in dir(c.c) if x.startswith(("g_ion", "e_ion", "pow_", "slope_", "k_", "e_a", "e_b", "e_c", "tau_max"))]:
        for cell in (e, f):
            getattr(c.c, key)[0, n.idx[cell]] = getattr(c.c, key)[0, src]
    for cell in (e, f):
        c.c.c_m[n.idx[cell]] = c.c.c_m[src]
c.gmax[gc] = 0.
cells = [n.idx[x] for x in ("RG_E_r", e, f)]
print("endo" if ENDO else "leaky", "pattern cells; rhythm-to-pattern synapses set to zero")
print("  Ghyp x   period s   bursts in 8 s   frequency / rhythm frequency   E peak mV   F peak mV")
for scale in [0.02, 0.04, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85, 1., 1.3, 1.7]:
    for key in ("V", "b_gate", "c_gate"):
        getattr(c.c, key)[:] = 0.
    c.gmax[gh] = base[2:] * scale
    c.c.g_max_non[c.post, c.pre] = c.gmax
    z = np.empty((5500, 3))
    for k in range(5500):
        u[n.ports["HUNT_INIT_E_r"]] = 1.2 + 2 * (k < 50)
        u[n.ports["HUNT_INIT_F_l"]] = 1.2 + 2 * (k < 50)
        c.forward(u)
        z[k] = c.V[cells]
    t = np.arange(5500) * .002
    w = t >= 3.
    rg = z[w, 0]; thr = .5 * (rg.max() + rg.min())
    on = np.flatnonzero((rg[:-1] <= thr) & (rg[1:] > thr)) + 1; on = on[t[on] >= 3.]
    T = np.median(np.diff(t[on])) if len(on) > 2 else float("nan")
    out = []
    for col in (1, 2):
        v = z[w, col]; th = .5 * (v.max() + v.min())
        o = np.flatnonzero((v[:-1] <= th) & (v[1:] > th)) + 1
        out.append((len(o), v.max(), v.min()))
    fr = out[0][0] / (t[w][-1] - t[w][0]) * T if T == T else float("nan")
    print(f"  {scale:5.2f}   {T:7.3f}   {out[0][0]:5d}           {fr:6.2f}                {out[0][1]:5.2f}       {out[1][1]:5.2f}   (min {out[0][2]:.2f}, {out[1][2]:.2f})")
