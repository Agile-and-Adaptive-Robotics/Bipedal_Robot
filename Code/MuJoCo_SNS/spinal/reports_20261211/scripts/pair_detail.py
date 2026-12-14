"""Detail of one design point: when the extensor and flexor pattern cells of a pair burst, cycle by cycle.

    D:\\Anaconda\\envs\\myo\\python.exe pair_detail.py endo|leaky pair gc_scale,ghyp_scale [gc_scale,ghyp_scale ...]

pair = knee_r, knee_l, hip_r, hip_l, ank_r, ank_l. Phase 0 = onset of the same side's extensor rhythm cell.
Prints the wiring of the pair once, then for every cycle the onset and offset phases of both pattern cells in percent.
"""
import sys

sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
from compile_network import *  # noqa: F401,F403,E402
import numpy as np

ENDO = sys.argv[1] == "endo"
PAIR = sys.argv[2]
POINTS = [tuple(float(x) for x in a.split(",")) for a in sys.argv[3:]] or [(1., 1.)]
CM0 = None
n, m, d = build(contra_fraction=.5, stage=1, hip_input=0.)
c = n.compiled
u = n.make_inputs()
u[n.ports["DRIVE"]] = 2.5
for ph in ("F", "E"):
    for side in ("l", "r"):
        u[n.ports[f"HUNT_INIT_{ph}_{side}"]] = 1.2
joint, sd = PAIR.split("_")
pre, inn = {"knee": ("PF_KNEE-", "PF_IN_KNEE-"), "hip": ("PF_HIP-", "PF_IN_HIP-"), "ank": ("PF_ANK-", "PF_IN_ANK-")}[joint]
E, F = pre + "E_" + sd, pre + "F_" + sd
ie, if_ = inn + "E_" + sd, inn + "F_" + sd
into = lambda x: [(n.names[c.pre[i]], round(float(c.gmax[i]), 3)) for i in np.flatnonzero(c.post == n.idx[x])]  # noqa: E731
outof = lambda x: [(n.names[c.post[i]], round(float(c.gmax[i]), 3)) for i in np.flatnonzero(c.pre == n.idx[x])]  # noqa: E731
print(f"pair {E}, {F}; interneurons {ie} ({ie in n.names}), {if_} ({if_ in n.names})")
print("  into E:", into(E)); print("  into F:", into(F)); print("  E sends to:", outof(E)[:6]); print("  F sends to:", outof(F)[:6])


def eid(a, b):
    e = np.flatnonzero((c.pre == n.idx[a]) & (c.post == n.idx[b]))
    return int(e[0]) if len(e) == 1 else None


rg = ("RG_E_" + sd, "RG_F_" + sd)
gc = [x for x in (eid(rg[0], E), eid(rg[1], F)) if x is not None]
gh = [x for x in ((eid(F, if_), eid(if_, E), eid(E, ie), eid(ie, F)) if ie in n.names and if_ in n.names else ()) if x is not None]
base = c.gmax[gc + gh].copy()
CM0 = float(c.c.c_m[n.idx[F]])
if ENDO:
    src = n.idx["RG_E_" + sd]
    for key in [x for x in dir(c.c) if x.startswith(("g_ion", "e_ion", "pow_", "slope_", "k_", "e_a", "e_b", "e_c", "tau_max"))]:
        for cell in (E, F):
            getattr(c.c, key)[0, n.idx[cell]] = getattr(c.c, key)[0, src]
    for cell in (E, F):
        c.c.c_m[n.idx[cell]] = c.c.c_m[src]
print("mode", "endo" if ENDO else "leaky", "| base Gc uS", np.round(base[:len(gc)], 4).tolist(), "Ghyp uS", np.round(base[len(gc):], 4).tolist())
BI = {"knee": ["PF_BI_JOINT_HAM_" + sd, "PF_BI_JOINT_RECT_" + sd, "PF_BI_JOINT_GAS_" + sd], "hip": ["PF_BI_JOINT_HAM_" + sd, "PF_BI_JOINT_RECT_" + sd], "ank": ["PF_BI_JOINT_GAS_" + sd]}[joint]
BI = [x for x in BI if x in n.names]
print("biarticular layers:", {x: (into(x), outof(x)[:4]) for x in BI})
IaIN = np.array([n.idx[x] for x in n.names if x.startswith("IaIN_")], int)
IaIN_max = 0.
cells = [n.idx[x] for x in (rg[0], rg[1], E, F) + tuple(BI)]
for gcs, ghs, *cms in POINTS:
    cms = cms[0] if cms else 1.
    c.c.c_m[n.idx[F]] = CM0 * cms
    for key in ("V", "b_gate", "c_gate"):
        getattr(c.c, key)[:] = 0.
    c.gmax[gc] = base[:len(gc)] * gcs
    c.gmax[gh] = base[len(gc):] * ghs
    c.c.g_max_non[c.post, c.pre] = c.gmax
    z = np.empty((7500, len(cells)))
    for k in range(7500):
        u[n.ports["HUNT_INIT_E_r"]] = 1.2 + 2 * (k < 50)
        u[n.ports["HUNT_INIT_F_l"]] = 1.2 + 2 * (k < 50)
        c.forward(u)
        z[k] = c.V[cells]
        if k % 50 == 0:
            IaIN_max = max(IaIN_max, float(np.max(np.abs(c.V[IaIN]))))
    t = np.arange(7500) * .002
    rgv = z[:, 0]; thr = .5 * (rgv.max() + rgv.min())
    on = np.flatnonzero((rgv[:-1] <= thr) & (rgv[1:] > thr)) + 1; on = on[t[on] >= 4.]
    T = float(np.median(np.diff(t[on])))
    print(f"\nGc x{gcs:.2f} = {base[0]*gcs:.3f} uS, Ghyp x{ghs:.2f} = {base[len(gc)]*ghs:.2f} uS, flexor-cell capacitance x{cms:.2f} = {CM0*cms:.3f} nF | rhythm period {T:.3f} s, rhythm E burst {100*np.mean([np.flatnonzero((rgv[a:]<=thr))[0] for a in on[:-1]])*0.002/T:.0f} %")
    print(f"  largest type-Ia inhibitory interneuron voltage over the run: {IaIN_max:.1e} mV ({len(IaIN)} cells); sensory input to the network: none (no body)")
    for name, col in [("extensor PF", 2), ("flexor PF", 3)] + [(x, 4 + i) for i, x in enumerate(BI)]:
        v = z[:, col]; th = .5 * (v.max() + v.min())
        up = np.flatnonzero((v[:-1] <= th) & (v[1:] > th)) + 1; dn = np.flatnonzero((v[:-1] > th) & (v[1:] <= th)) + 1
        per = []
        for a, b in zip(on[:-1], on[1:]):
            ups = [100. * (t[x] - t[a]) / T for x in up if t[a] <= t[x] < t[b]]
            dns = [100. * (t[x] - t[a]) / T for x in dn if t[a] <= t[x] < t[b]]
            per.append(" / ".join(f"{x:.0f}-{y:.0f}" for x, y in zip(ups, dns + [ups[-1] + 100. if len(dns) < len(ups) else 0.])))
        pk = [100. * (t[a + int(np.argmax(v[a:b]))] - t[a]) / T for a, b in zip(on[:-1], on[1:])]
        print(f"  {name:11s} range {v.min():.2f}..{v.max():.2f} mV, peak at {np.mean(pk):.0f} %; bursts per cycle (onset-offset phase %): " + " | ".join(per))
