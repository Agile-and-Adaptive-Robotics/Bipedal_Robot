"""Raw voltages of one base trial of the deafferented network, on 100 phase bins (0 = right extensor rhythm cell onset)."""
import sys
import json
import numpy as np
sys.argv = [sys.argv[0], "diag", "1", "1"]
sys.path.insert(0, r"D:/temp/queue_20261211/combo")
import tune_timing as T
T.build_worker()
ones = dict(hip_gc=1., hip_ghyp=1., knee_gc=1., knee_ghyp=1., rect_hipf=1., rect_kneee=1., rect_rf=1., ham_kneef=1., ham_hipe=1., ham_mn=1.,
            gas_kneef=1., gas_mn=1., pair_inh=1., kneee_vas=1., hipf_iliacus=1., hip_nap=0., knee_nap=0., nap_tau=.5, rgf_rect=0., rge_ham=0., kneef_bifemsh=1.)
r = T.evaluate(ones)
print("value", round(r["raw"], 3))
K = T.K
names = K["names"]
c, u, cells = K["c"], K["u"], K["cells"]
want = ["RG_E_r", "RG_F_r", "PF_HIP-E_r", "PF_HIP-F_r", "PF_KNEE-E_r", "PF_KNEE-F_r", "PF_BI_JOINT_RECT_r", "PF_BI_JOINT_HAM_r", "PF_BI_JOINT_GAS_r",
        "PF_HUNT_TONIC", "MN_iliacus_r", "MN_psoas_r", "MN_glut_max1_r", "MN_vas_int_r", "MN_rect_fem_r", "MN_bifemsh_r", "MN_semimem_r", "MN_tib_ant_r", "MN_soleus_r", "RC_vas_int_r"]
idx = [names.index(x) for x in want]
for x, s in zip(("V", "V_last", "b_gate", "b_gate_last", "c_gate", "c_gate_last"), (K["state"][0], K["state"][0], K["state"][1], K["state"][1], K["state"][2], K["state"][2])):
    getattr(c.c, x)[:] = s
z = np.empty((T.SETTLE + T.MEASURE, len(idx)))
for k in range(T.SETTLE + T.MEASURE):
    c.forward(u)
    z[k] = c.V[idx]
t = np.arange(T.SETTLE + T.MEASURE) * .002
rg = z[:, 0]
on = np.flatnonzero((rg[:-1] <= 0) & (rg[1:] > 0)) + 1
on = on[t[on] > 6.]
Tp = np.mean(np.diff(t[on]))
print("rhythm period", round(Tp, 3), "onsets", np.round(t[on], 2))
for j, x in enumerate(want):
    prof = np.zeros(100)
    for a in on[:-1]:
        ph = (t - t[a]) / Tp * 100.
        m = ph < 100.
        prof += np.interp(np.arange(100) + .5, ph[m], z[m, j], left=0., right=0.) / len(on[:-1])
    print(f"{x:20s} min {z[:, j].min():7.2f} max {z[:, j].max():7.2f} mV | " + " ".join(f"{v:5.1f}" for v in prof[::5]))
