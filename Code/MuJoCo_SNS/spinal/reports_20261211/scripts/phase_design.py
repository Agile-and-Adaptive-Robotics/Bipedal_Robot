"""Phase lead or lag between the rhythm and a pattern pair (Deng 2022, section 3.2) on the combined network.

    D:\\Anaconda\\envs\\myo\\python.exe phase_design.py <out json> [fast]

For the knee pair and the hip pair, separately in one run of the deafferented network: the rhythm-to-pattern
synapses (Gc) and the pair's mutual inhibition (Ghyp) are each scaled over a grid. Every point runs 3 s to
settle and 8 s to measure. The pattern cell's onset and offset are read against the rhythm cell's onset in the
same cycle. Lead is negative (the pattern cell starts before the rhythm cell), in percent of the rhythm period.
Deng 2022: Biomimetics 7(4):226, sections 3.2.1 and Figure 5.
"""
import json
import sys
import time

sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
from compile_network import *  # noqa: F401,F403,E402
import numpy as np

DT = .002
OUT = Path(sys.argv[1])
MODE = sys.argv[2] if len(sys.argv) > 2 else ""
FAST = MODE == "fast"
ENDO = MODE == "endo"  # pattern cells get the rhythm cells' persistent-sodium current (Deng 2022, Table A1)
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


PAIRS = {
    "knee_r": dict(rg=("RG_E_r", "RG_F_r"), pf=("PF_KNEE-E_r", "PF_KNEE-F_r"), inn="PF_IN_KNEE-", side="_r"),
    "hip_l": dict(rg=("RG_E_l", "RG_F_l"), pf=("PF_HIP-E_l", "PF_HIP-F_l"), inn="PF_IN_HIP-", side="_l"),
}
for p in PAIRS.values():
    e, f = p["pf"]
    ie, if_ = p["inn"] + "E" + p["side"], p["inn"] + "F" + p["side"]
    p["gc"] = [eid(p["rg"][0], e), eid(p["rg"][1], f)]
    # mutual inhibition runs through interneurons: each pattern cell drives the interneuron that inhibits its antagonist
    p["ghyp"] = [eid(f, if_), eid(if_, e), eid(e, ie), eid(ie, f)]
    p["base"] = c.gmax[p["gc"] + p["ghyp"]].copy()
    p["cells"] = [n.idx[x] for x in (p["rg"][0], e, p["rg"][1], f)]
if ENDO:
    src = n.idx['RG_E_r']
    for key in [x for x in dir(c.c) if x.startswith(('g_ion', 'e_ion', 'pow_', 'slope_', 'k_', 'e_a', 'e_b', 'e_c', 'tau_max'))]:
        for p_ in PAIRS.values():
            for cell in p_['pf']:
                getattr(c.c, key)[0, n.idx[cell]] = getattr(c.c, key)[0, src]
    for p_ in PAIRS.values():
        for cell in p_['pf']:
            c.c.c_m[n.idx[cell]] = c.c.c_m[src]
    print('pattern cells given the rhythm cells persistent-sodium current and capacitance', flush=True)
# settle from a fixed kick, then reuse that state for every grid point
for k in range(2500):
    u[n.ports["HUNT_INIT_E_r"]] = 1.2 + 2 * (k < 50)
    u[n.ports["HUNT_INIT_F_l"]] = 1.2 + 2 * (k < 50)
    c.forward(u)
STATE = tuple(getattr(c.c, x).copy() for x in ("V", "b_gate", "c_gate"))
u[n.ports["HUNT_INIT_E_r"]] = u[n.ports["HUNT_INIT_F_l"]] = 1.2
GC = [.15, .25, .4, .6, .85, 1., 1.3] if not FAST else [.3, .6, 1.]
GHYP = [.35, .5, .7, 1., 1.4, 2., 2.8] if not FAST else [.5, 1., 2.]
if ENDO:
    GC = [.02, .05, .1, .15, .25, .4, .6, 1.]
    GHYP = [.08, .12, .18, .25, .35, .5, .7, 1.]


def restore():
    for key, v in zip(("V", "b_gate", "c_gate"), STATE):
        setattr(c.c, key, v.copy())


def read(pair, z):
    rg_e, pf_e, rg_f, pf_f = z.T
    thr = lambda v: .5 * (v.max() + v.min())  # noqa: E731
    up = lambda v: np.flatnonzero((v[:-1] <= thr(v)) & (v[1:] > thr(v))) + 1  # noqa: E731
    dn = lambda v: np.flatnonzero((v[:-1] > thr(v)) & (v[1:] <= thr(v))) + 1  # noqa: E731
    te, tf, pe, pf = up(rg_e), up(rg_f), up(pf_e), up(pf_f)
    if len(te) < 3 or len(pe) < 2:
        return dict(locked=False, note="rhythm onsets %d, pattern onsets %d" % (len(te), len(pe)), bursts_per_cycle=len(pe) / max(1, len(te)), pf_e_peak_mV=float(pf_e.max()))
    T = float(np.median(np.diff(te))) * DT
    rel = lambda a, b: [(x - b[np.argmin(abs(b - x))]) * DT / T * 100. for x in a]  # noqa: E731
    on, off = rel(pe, te), rel(dn(pf_e), dn(rg_e))
    on_f, off_f = rel(pf, tf), rel(dn(pf_f), dn(rg_f))
    burst = lambda on, off: np.mean([off[off > t][0] - t for t in on if (off > t).any()]) * DT / T * 100.  # noqa: E731
    return dict(locked=len(pe) == len(te) and np.std(on) < 1., period_s=T, lead_on_pct=float(np.mean(on)), lead_off_pct=float(np.mean(off)),
                spread_on_pct=float(np.std(on)), flex_on_pct=float(np.mean(on_f)), flex_off_pct=float(np.mean(off_f)),
                rg_e_burst_pct=float(burst(te, dn(rg_e))),
                pf_e_burst_pct=float(burst(pe, dn(pf_e))),
                pf_e_peak_mV=float(pf_e.max()), rg_e_peak_mV=float(rg_e.max()), bursts_per_cycle=len(pe) / max(1, len(te)))


result = {"source": "Deng 2022 Biomimetics 7(4):226 section 3.2; combined BiW2Lvar+ network, deafferented", "gc_scale": GC, "ghyp_scale": GHYP,
          "base_uS": {k: {"gc": [float(x) for x in v["base"][:2]], "ghyp": [float(x) for x in v["base"][2:]]} for k, v in PAIRS.items()}, "grid": {}}
tick = time.time()
for i, gcs in enumerate(GC):
    for j, gh in enumerate(GHYP):
        restore()
        for p in PAIRS.values():
            c.gmax[p["gc"]] = p["base"][:2] * gcs
            c.gmax[p["ghyp"]] = p["base"][2:] * gh
        c.c.g_max_non[c.post, c.pre] = c.gmax
        z = np.empty((4000, 4 * len(PAIRS)))
        for k in range(1500):  # 3 s settle
            c.forward(u)
        for k in range(4000):  # 8 s measure
            c.forward(u)
            z[k] = c.V[[x for p in PAIRS.values() for x in p["cells"]]]
        for q, (name, p) in enumerate(PAIRS.items()):
            result["grid"].setdefault(name, {})[f"{i},{j}"] = dict(gc_scale=gcs, ghyp_scale=gh, **read(p, z[:, 4 * q:4 * q + 4]))
        if i == 0 and j == 0:
            print("first grid point took %.1f s" % (time.time() - tick), flush=True)
    OUT.write_text(json.dumps(result, indent=0, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")
print("total %.0f s" % (time.time() - tick))
for name, p in PAIRS.items():
    print(f"\n== {name}: pattern-onset lead in percent of the rhythm cycle (negative = earlier than the rhythm cell); * = not locked, value = bursts per rhythm cycle")
    print("Ghyp\\Gc  " + " ".join(f"{g:>8.2f}" for g in GC))
    for j, gh in enumerate(GHYP):
        row = [result["grid"][name][f"{i},{j}"] for i in range(len(GC))]
        print(f"{gh:>6.2f}  " + " ".join(("*" if not r["locked"] else " ") + f"{r.get('lead_on_pct', r.get('bursts_per_cycle', float('nan'))):7.1f}" for r in row))
    print("   pattern-offset lead")
    for j, gh in enumerate(GHYP):
        row = [result["grid"][name][f"{i},{j}"] for i in range(len(GC))]
        print(f"{gh:>6.2f}  " + " ".join(("*" if not r["locked"] else " ") + f"{r.get('lead_off_pct', float('nan')):7.1f}" for r in row))
