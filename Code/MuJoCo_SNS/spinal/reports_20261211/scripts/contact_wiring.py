"""Where ground-contact and force (type Ib) signals go in the built stepping network, and with what sign.

    D:\\Anaconda\\envs\\myo\\python.exe contact_wiring.py [stage]

Builds the stepping network the way the coupled trials do (stage 4 unless a stage is given) and prints, for the right
leg: every synapse out of the heel, toe, load, and type-Ib cells; every synapse into the two rhythm half-centers; and
the inputs of two motor cells that show the type-Ib pathways. Excitatory synapses reverse at +8 mV, inhibitory at -5 mV.
"""
import sys
from collections import defaultdict

sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
from compile_network import build  # noqa: E402
import numpy as np  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
stage = int(sys.argv[1]) if len(sys.argv) > 1 else 4
n, m, d = build(contra_fraction=.5, stage=stage, hip_input=0.)
c = n.compiled
names = list(n.names)
idx = {x: i for i, x in enumerate(names)}
pre = np.array([names[x] for x in c.pre])
post = np.array([names[x] for x in c.post])
g = np.asarray(c.gmax, float)
rev = np.asarray(c.reversal, float)
kind = np.where(rev > 0, "+", "-")


def fam(x):
    if x.startswith("Ib_"):
        return "Ib_(any muscle)"
    return x.rsplit("_", 1)[0] if x.endswith(("_r", "_l")) else x


def table(mask, title, by_source=True):
    groups = defaultdict(list)
    for e in np.flatnonzero(mask & (g > 1e-9)):
        key = (fam(pre[e]) if by_source else fam(post[e]), fam(post[e]) if by_source else fam(pre[e]), kind[e])
        groups[key].append(g[e])
    print(f"\n{title}: {sum(len(v) for v in groups.values())} synapses")
    for (a, b, k), v in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        print(f"  {a:26s} -> {b:28s} {k}  n {len(v):3d}  conductance {min(v):.4g} to {max(v):.4g} uS")


sens = np.array([x.startswith(("HEEL_", "TOE_", "TOEDF_", "LOAD_", "Ib_")) for x in pre])
right = np.array([x.endswith("_r") for x in pre]) | np.array([x.endswith("_r") for x in post])
table(sens & right, f"stage {stage}: synapses out of heel, toe, and load cells (right leg or trunk)")
for cell in ("RG_E_r", "RG_F_r"):
    e = np.flatnonzero((post == cell) & (g > 1e-9))
    print(f"\ninto {cell}: " + ", ".join(f"{pre[x]} {kind[x]}{g[x]:.4g}" for x in sorted(e, key=lambda x: -g[x])))
for cell in ("MN_vas_int_r", "MN_soleus_r"):
    e = np.flatnonzero((post == cell) & (g > 1e-9))
    print(f"\ninto {cell}: " + ", ".join(f"{pre[x]} {kind[x]}{g[x]:.4g}" for x in sorted(e, key=lambda x: -g[x])))
for cell in ("IBIN_vas_int_r", "IBEXC_vas_int_r", "IBIN_soleus_r", "IBEXC_soleus_r"):
    if cell in idx:
        e = np.flatnonzero((pre == cell) & (g > 1e-9))
        i = np.flatnonzero((post == cell) & (g > 1e-9))
        print(f"\n{cell}: in [" + ", ".join(f"{pre[x]} {kind[x]}{g[x]:.4g}" for x in i) + "]  out [" + ", ".join(f"{post[x]} {kind[x]}{g[x]:.4g}" for x in e) + "]")
print("\nIb-related cell names:", sorted({x for x in names if x.startswith(("IBIN", "IBEXC", "Ib_")) and (x.endswith("_r") or not x.endswith("_l"))})[:80])
