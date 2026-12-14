import sys
import numpy as np
sys.argv = [sys.argv[0], "diag", "1", "1"]
sys.path.insert(0, r"D:/temp/queue_20261211/combo")
import tune_timing as T
T.build_worker()
ones = dict(hip_gc=1., hip_ghyp=1., knee_gc=1., knee_ghyp=1., rect_hipf=1., rect_kneee=1., rect_rf=1., ham_kneef=1., ham_hipe=1., ham_mn=1.,
            gas_kneef=1., gas_mn=1., pair_inh=1., kneee_vas=1., hipf_iliacus=1., hip_nap=0., knee_nap=0., nap_tau=.5, nap_eb=2., rgf_rect=0., rge_ham=0., kneef_bifemsh=1.)
r = T.evaluate(ones)
K = T.K
names, col, z, t, on, Tp = K["names"], K["col"], K["last"]["z"], K["last"]["t"], K["last"]["on"], K["last"]["T"]
print("idx check: names.index(MN_vas_int_r)", names.index("MN_vas_int_r"), "n.idx", K["c"].V.shape)
for g in ("knee extensors", "hip flexors"):
    dg = K["drives"][g]
    print(g, "motor cells:", [names[x] for x in dg["mn"]][:12])
    print("   drive edges:", [(names[int(K['c'].pre[i])], names[int(K['c'].post[i])][:14], round(float(K['c'].gmax[i]), 4), round(float(dg['lo'][j]), 2), round(float(dg['hi'][j]), 2)) for j, i in enumerate(dg["edges"])][:12])
    for x in list(dg["mn"])[:6] + list(dg["pre"])[:6]:
        v = z[:, col[x]]
        prof = np.zeros(100)
        for a in on[:-1]:
            ph = (t - t[a]) / Tp * 100.
            m = ph < 100.
            prof += np.interp(np.arange(100) + .5, ph[m], v[m], left=0., right=0.) / len(on[:-1])
        print(f"   {names[x]:22s} min {v.min():7.2f} max {v.max():7.2f} | " + " ".join(f"{q:5.1f}" for q in prof[::10]))
