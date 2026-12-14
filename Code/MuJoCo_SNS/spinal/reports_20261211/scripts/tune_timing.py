"""Step 1 of the method: timing only. Search of the central synapses on the deafferented network, no body.

    D:\\Anaconda\\envs\\myo\\python.exe -I tune_timing.py <study> <trials> <workers> [stop file]

Network: the combined controller's stage-1 build. Every synapse to or from the type-Ia inhibitory interneurons and every
sensory cell is cut, and no sensory input exists (there is no body), so only the rhythm cells drive the pattern cells.
Rule for the targets (from the reference file, 7-sample moving average): a joint's flexors are needed while the joint
moves toward flexion and its extensors while it moves toward extension. The loading yield of the knee (93 to 106 %)
belongs to the extensors, which brake it, and the ankle's stance dorsiflexion (to 63 %) to the plantarflexors, which brake
it. Hip angle positive = flexed, knee negative = flexed, ankle positive = dorsiflexed. A biarticular muscle counts at one
joint: the hamstrings at the hip, rectus femoris at the knee, the gastrocnemii at the ankle.
Drive of a muscle group = sum over its motor cells of (excitatory synapse conductance x presynaptic voltage), tonic and
Renshaw cells excluded, scaled by its own maximum, averaged over the stride cycles and read on 100 phase bins; phase 0 =
onset of that side's extensor rhythm cell. Miss = mean of (1 - drive) inside the group's windows; spill = mean of the
drive outside them; weak = 1 - (peak-to-peak motor-cell voltage) / 0.4 mV when below 0.4 mV, else 0.
Score = mean over hip flexors, hip extensors, knee extensors, knee flexors, ankle plantarflexors, ankle dorsiflexors of
(miss + spill) + 0.5 x mean of weak. +2 when the rhythm is not regular (cycle-to-cycle period spread above 5 %),
+9 when a leg has fewer than 3 cycles.
Pattern cells can be given the rhythm cells' persistent-sodium current (Deng 2022: his pattern cells have it, Table A1);
hip_nap and knee_nap scale its conductance (12 uS at 1), nap_tau scales its inactivation time constant (0.631 s at 1),
nap_eb sets the voltage at which it half-inactivates (2 mV in the rhythm cells; a lower value lets a driven cell switch
itself off, which is what ends a burst early).
Two new synapse groups, rhythm flexor cell to the rectus layer and rhythm extensor cell to the hamstring layer, test
Deng 2023's alternative of feeding the biarticular layers from the rhythm cells directly (0 = not used), and two routes
from the knee-extensor pattern cell to the hamstring layer (base 0.4 uS) and to the gluteus maximus cells (base 0.1 uS),
which let the hip extensors start in late swing, where that cell already fires.
Escape: E1 best score at or below 0.25; E2 no 3 % improvement over the last 150 trials after 300; E3 trial count or
the cap time hh:mm from the environment variable TUNE_CAP; E4 the stop file exists. Every finished trial is one line in
out\\tune_timing_<study>.jsonl and out\\best_timing_<study>.json is rewritten after every batch.
"""
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
REF = Path(r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\gait_refs\ong_speed_075.npz")
STUDY, NTRIALS, WORKERS = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
STOP = Path(sys.argv[4]) if len(sys.argv) > 4 else OUT / "STOP_TIMING"
LOG = OUT / f"tune_timing_{STUDY}.jsonl"
BEST = OUT / f"best_timing_{STUDY}.json"
SETTLE, MEASURE, BASE_SETTLE = 1500, 4000, 2500
E1, AMP_FLOOR = .25, .4

DISTS = {
    "hip_gc": (.15, 2.), "hip_ghyp": (.25, 2.8), "hip_nap": (0., 1.),
    "knee_gc": (.15, 2.), "knee_ghyp": (.25, 2.8), "knee_nap": (0., 1.), "nap_tau": (.05, 1.), "nap_eb": (0., 2.),
    "rect_hipf": (.3, 8.), "rect_kneee": (.2, 5.), "rect_rf": (.5, 6.),
    "ham_kneef": (.3, 1.5), "ham_hipe": (.1, 40.), "ham_mn": (.5, 1.5),
    "gas_kneef": (.3, 1.5), "gas_mn": (.5, 6.), "pair_inh": (.2, 3.),
    "rgf_rect": (0., .8), "rge_ham": (0., .8),
    "ank_gc": (.15, 2.), "ank_ghyp": (.25, 2.8), "ank_nap": (0., 1.), "ank_pf_mn": (1., 40.), "ank_df_mn": (.3, 2.),
    "kneee_ham": (0., 3.), "kneee_glut": (0., 3.),
    "kneee_vas": (.7, 1.6), "kneef_bifemsh": (0., 1.2), "hipf_iliacus": (.5, 2.5),
}
# synapse groups: factor -> (presynaptic prefix, postsynaptic prefix); base conductances are read from the build
GROUPS = {
    "hip_gc": [("RG_E_", "PF_HIP-E_"), ("RG_F_", "PF_HIP-F_")],
    "hip_ghyp": [("PF_HIP-E_", "PF_IN_HIP-"), ("PF_IN_HIP-", "PF_HIP-"), ("PF_HIP-F_", "PF_IN_HIP-"), ("PF_IN_HIP-", "PF_HIP-F_")],
    "knee_gc": [("RG_E_", "PF_KNEE-E_"), ("RG_F_", "PF_KNEE-F_")],
    "knee_ghyp": [("PF_KNEE-E_", "PF_IN_KNEE-"), ("PF_IN_KNEE-", "PF_KNEE-"), ("PF_KNEE-F_", "PF_IN_KNEE-"), ("PF_IN_KNEE-", "PF_KNEE-F_")],
    "rect_hipf": [("PF_HIP-F_", "PF_BI_JOINT_RECT_")],
    "rect_kneee": [("PF_KNEE-E_", "PF_BI_JOINT_RECT_")],
    "rect_rf": [("PF_BI_JOINT_RECT_", "MN_rect_fem_")],
    "ham_kneef": [("PF_KNEE-F_", "PF_BI_JOINT_HAM_")],
    "ham_hipe": [("PF_HIP-E_", "PF_BI_JOINT_HAM_")],
    "ham_mn": [("PF_BI_JOINT_HAM_", ("MN_semimem_", "MN_semiten_", "MN_bifemlh_"))],
    "gas_kneef": [("PF_KNEE-F_", "PF_BI_JOINT_GAS_")],
    "gas_mn": [("PF_BI_JOINT_GAS_", ("MN_med_gas_", "MN_lat_gas_"))],
    "pair_inh": [("PF_IN_BI_PAIR_HAM_", "PF_BI_JOINT_RECT_"), ("PF_IN_BI_PAIR_RECT_", "PF_BI_JOINT_HAM_")],
    "rgf_rect": [("RG_F_", "PF_BI_JOINT_RECT_")],
    "rge_ham": [("RG_E_", "PF_BI_JOINT_HAM_")],
    "kneee_vas": [("PF_KNEE-E_", "MN_vas_")],
    "kneef_bifemsh": [("PF_KNEE-F_", "MN_bifemsh_")],
    "hipf_iliacus": [("PF_HIP-F_", ("MN_iliacus_", "MN_psoas_"))],
    "ank_gc": [("RG_E_", "PF_FUNC_ANKLE_Z_P_"), ("RG_F_", "PF_FUNC_ANKLE_Z_N_")],
    "ank_ghyp": [("PF_FUNC_ANKLE_Z_P_", "PF_IN_FUNC_ANKLE_Z_"), ("PF_IN_FUNC_ANKLE_Z_", "PF_FUNC_ANKLE_Z_")],
    "ank_pf_mn": [("PF_FUNC_ANKLE_Z_P_", ("MN_soleus_", "MN_tib_post_", "MN_flex_dig_", "MN_flex_hal_"))],
    "ank_df_mn": [("PF_FUNC_ANKLE_Z_N_", ("MN_tib_ant_", "MN_ext_dig_", "MN_ext_hal_"))],
    "kneee_ham": [("PF_KNEE-E_", "PF_BI_JOINT_HAM_")],
    "kneee_glut": [("PF_KNEE-E_", "MN_glut_max")],
}
NAP, NAP_G, TAU = {"hip": "hip_nap", "knee": "knee_nap", "ank": "ank_nap"}, 12.0, 0.63137
DRIVES = {
    "hip flexors": ["MN_iliacus_", "MN_psoas_", "MN_sar_", "MN_tfl_", "MN_grac_"],
    "hip extensors": ["MN_glut_max1_", "MN_glut_max2_", "MN_glut_max3_", "MN_semimem_", "MN_semiten_", "MN_bifemlh_"],
    "knee extensors": ["MN_vas_med_", "MN_vas_int_", "MN_vas_lat_", "MN_rect_fem_"],
    "knee flexors": ["MN_bifemsh_"],
    "ankle plantarflexors": ["MN_soleus_", "MN_med_gas_", "MN_lat_gas_"], "ankle dorsiflexors": ["MN_tib_ant_"],
}
K = None


def human_masks():
    ref = np.load(REF, allow_pickle=False)
    w = 7
    vel = {}
    for j in ("hip", "knee", "ankle"):
        y = np.asarray(ref["r_" + j], float).reshape(-1)
        z = np.convolve(np.r_[y[-w:], y, y[:w]], np.ones(w) / w, "same")[w:w + len(y)]
        vel[j] = np.gradient(z)
    ph = np.arange(100)
    knee_flex = vel["knee"] <= 0
    yield_ = (ph >= 93) | (ph <= 5)          # loading yield: braked by the extensors
    knee_flex &= ~yield_
    ank_df = (vel["ankle"] > 0) & (ph > 63)              # the ankle's stance dorsiflexion is braked by the plantarflexors
    return {"hip flexors": vel["hip"] > 0, "hip extensors": vel["hip"] <= 0, "knee extensors": ~knee_flex, "knee flexors": knee_flex,
            "ankle plantarflexors": ~ank_df, "ankle dorsiflexors": ank_df}


MASKS = human_masks()


def build_worker():
    """One network per worker process, settled once from a fixed kick; its state is reused by every trial."""
    sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
    import compile_network as CN
    import build_network as BN
    import controller as C
    original = C.HuntNetwork

    class Layered(original):
        def compile(self, dt=None, graded_profile=None):
            existing = {(int(x["source"]), int(x["destination"])) for x in self.net.connections}
            for side in ("l", "r"):
                for s, t, g in (("RG_F_", "PF_BI_JOINT_RECT_", 0.4), ("RG_E_", "PF_BI_JOINT_HAM_", 0.4),
                                ("PF_KNEE-E_", "PF_BI_JOINT_HAM_", 0.4), ("PF_KNEE-E_", "MN_glut_max1_", 0.1),
                                ("PF_KNEE-E_", "MN_glut_max2_", 0.1), ("PF_KNEE-E_", "MN_glut_max3_", 0.1)):
                    if (self.idx[s + side], self.idx[t + side]) not in existing:
                        self.net.add_connection(BN._syn(g, True), s + side, t + side)
            super().compile(dt, graded_profile)
    C.HuntNetwork = Layered
    try:
        n, m, d = CN.build(contra_fraction=.5, stage=1, hip_input=0.)
    finally:
        C.HuntNetwork = original
    c = n.compiled
    names = list(n.names)
    u = n.make_inputs()
    u[n.ports["DRIVE"]] = 2.5
    for ph in ("F", "E"):
        for side in ("l", "r"):
            u[n.ports[f"HUNT_INIT_{ph}_{side}"]] = 1.2
    edges = {}
    for key, pairs in GROUPS.items():
        ids = []
        for pre, post in pairs:
            for q in (post if isinstance(post, tuple) else (post,)):
                ids += [int(i) for i in np.flatnonzero([names[a].startswith(pre) and names[b].startswith(q) for a, b in zip(c.pre, c.post)])]
        edges[key] = np.array(sorted(set(ids)), int)
    assert all(len(v) for v in edges.values()), {k: len(v) for k, v in edges.items()}
    base = c.gmax.copy()
    pf = {"hip": [n.idx[f"PF_HIP-{ph}_{s}"] for s in ("l", "r") for ph in ("E", "F")],
          "knee": [n.idx[f"PF_KNEE-{ph}_{s}"] for s in ("l", "r") for ph in ("E", "F")],
          "ank": [n.idx[f"PF_FUNC_ANKLE_Z_{ph}_{s}"] for s in ("l", "r") for ph in ("P", "N")]}
    src = n.idx["RG_E_r"]
    keys = [k for k in dir(c.c) if k.startswith(("g_ion", "e_ion", "pow_", "slope_", "k_", "e_a", "e_b", "e_c", "tau_max"))]
    ion0 = {k: getattr(c.c, k).copy() for k in keys}
    rgion = {k: float(getattr(c.c, k)[0, src] if getattr(c.c, k).ndim == 2 else getattr(c.c, k)[src]) for k in keys}
    mn = [n.idx[x] for x in names if x.startswith("MN_")]
    # excitatory drive of each muscle group: the synapses into its motor cells, tonic and Renshaw cells excluded
    drives = {}
    for g, prefix in DRIVES.items():
        for side in ("r", "l"):                       # one group per leg
            tg = np.array([i for x, i in zip(names, range(len(names))) if x.endswith("_" + side) and any(x.startswith(q) for q in prefix)], int)
            e = np.flatnonzero(np.isin(c.post, tg) & (c.gmax > 0) & (c.reversal > -1.))
            e = np.array([int(i) for i in e if not names[c.pre[i]].startswith(("PF_HUNT_TONIC", "RC_"))], int)
            # the graded synapse opens linearly between the presynaptic voltages e_lo (shut) and e_hi (fully open)
            lo = np.array([c.e_lo[c.post[i], c.pre[i]] for i in e], float)
            hi = np.array([c.e_hi[c.post[i], c.pre[i]] for i in e], float)
            drives[g + " " + side] = dict(edges=e, mn=tg, pre=np.array([int(c.pre[i]) for i in e], int), lo=lo, hi=hi)
    cells = sorted(set([n.idx["RG_E_r"], n.idx["RG_E_l"]] + mn + [int(x) for g in drives.values() for x in g["pre"]]))
    col = {x: i for i, x in enumerate(cells)}
    for k in range(BASE_SETTLE):
        u[n.ports["HUNT_INIT_E_r"]] = 1.2 + 2 * (k < 50)
        u[n.ports["HUNT_INIT_F_l"]] = 1.2 + 2 * (k < 50)
        c.forward(u)
    state = tuple(getattr(c.c, x).copy() for x in ("V", "b_gate", "c_gate"))
    u[n.ports["HUNT_INIT_E_r"]] = u[n.ports["HUNT_INIT_F_l"]] = 1.2
    K = dict(c=c, u=u, names=names, edges=edges, base=base, pf=pf, keys=keys, ion0=ion0, rgion=rgion, cells=cells, state=state,
             drives=drives, col=col, rg=[col[n.idx["RG_E_r"]], col[n.idx["RG_E_l"]]])
    globals()["K"] = K
    return True


def setk(key, cell, val):
    """Write one cell's value of a compiled parameter, whether it is stored per cell or per channel and cell."""
    a = getattr(K["c"].c, key)
    if a.ndim == 2:
        a[0, cell] = val
    else:
        a[cell] = val


def apply(p):
    """Put one design's synapse factors, new synapses and pattern-cell currents on the worker's network."""
    c, u, edges, base, pf, keys, ion0, rgion, cells, state, drives, col, rg = (K[k] for k in
        ("c", "u", "edges", "base", "pf", "keys", "ion0", "rgion", "cells", "state", "drives", "col", "rg"))
    c.gmax[:] = base
    for key, ids in edges.items():
        c.gmax[ids] = base[ids] * p[key]
    for cell in pf["hip"] + pf["knee"] + pf["ank"]:   # persistent sodium of the pattern cells (Deng 2022, Table A1)
        for k in keys:
            a = ion0[k]
            setk(k, cell, a[0, cell] if a.ndim == 2 else a[cell])
    for joint in ("hip", "knee", "ank"):
        if p[NAP[joint]] > .02:
            for cell in pf[joint]:
                for k in keys:
                    setk(k, cell, rgion[k])
                setk("g_ion", cell, NAP_G * p[NAP[joint]])
                setk("tau_max_b", cell, TAU * p["nap_tau"])
                setk("e_b", cell, p["nap_eb"])
    c.c.g_max_non[c.post, c.pre] = c.gmax
    K["last_design"] = dict(p)


def restore():
    """Put every cell back on the settled state that was saved after the first kick."""
    c = K["c"]
    state = K["state"]
    for x, s in zip(("V", "V_last", "b_gate", "b_gate_last", "c_gate", "c_gate_last"), (state[0], state[0], state[1], state[1], state[2], state[2])):
        getattr(c.c, x)[:] = s


def evaluate(p):
    c, u, cells, state, drives, col, rg = (K[k] for k in ("c", "u", "cells", "state", "drives", "col", "rg"))
    apply(p)
    restore()
    z = np.empty((SETTLE + MEASURE, len(cells)))
    for k in range(SETTLE + MEASURE):
        c.forward(u)
        z[k] = c.V[cells]
    t = np.arange(SETTLE + MEASURE) * .002
    keep = t >= SETTLE * .002
    parts, info, penalty, bad = {}, {}, 0., []
    for side, rc in zip(("r", "l"), rg):
        r = z[:, rc]
        thr = .5 * (r[keep].max() + r[keep].min())
        on = np.flatnonzero((r[:-1] <= thr) & (r[1:] > thr)) + 1
        on = on[t[on] >= SETTLE * .002 + .5]
        if len(on) < 3:
            penalty += 4.5
            bad.append("few cycles " + side)
            continue
        periods = np.diff(t[on])
        if periods.max() > 1.05 * periods.min():
            penalty += 1.
            bad.append("irregular " + side)
        T = float(np.mean(periods))
        info["period " + side] = round(T, 3)
        for g in DRIVES:
            dg = drives[g + " " + side]
            pre = [col[x] for x in dg["pre"]]
            open_ = np.clip((z[:, pre] - dg["lo"]) / (dg["hi"] - dg["lo"]), 0., 1.) if len(pre) else np.zeros((len(z), 0))
            D = (c.gmax[dg["edges"]] * open_).sum(axis=1) if len(pre) else np.zeros(len(z))
            lo, hi = float(D[keep].min()), float(D[keep].max())
            d = (D - lo) / (hi - lo) if hi - lo > 1e-9 else np.zeros(len(z))      # timing of the modulation
            top = hi - lo
            prof = np.zeros(100)
            for a in on[:-1]:
                ph = (t - t[a]) / T * 100.
                m = ph < 100.
                prof += np.interp(np.arange(100) + .5, ph[m], d[m], left=0., right=0.) / len(on[:-1])
            v = z[:, [col[x] for x in dg["mn"]]].mean(axis=1)
            weak = max(0., 1. - (v[keep].max() - v[keep].min()) / AMP_FLOOR)
            if top <= 1e-9:
                weak = 1.
            mask = MASKS[g]
            parts[g + " " + side] = dict(miss=float(np.mean(1. - prof[mask])), spill=float(np.mean(prof[~mask])), weak=float(weak))
            info[g + " " + side] = "".join("#" if x else "." for x in prof > .5)
    K["last"] = dict(z=z, t=t, on=on, T=T)          # kept for diagnostics
    value = float(np.mean([x["miss"] + x["spill"] for x in parts.values()])) if parts else 9.
    weak = float(np.mean([x["weak"] for x in parts.values()])) if parts else 1.
    return dict(value=value + .5 * weak + penalty, timing=value, weak=weak, penalty=penalty, parts=parts, info=info, bad=bad)


def plain(o):
    return json.loads(json.dumps(o, default=lambda x: float(x)))


if __name__ == "__main__":
    import optuna
    optuna.logging.set_verbosity(optuna.logging.WARNING)
    print("human windows (phase 0 = loading onset, # = needed):", flush=True)
    for g, m in MASKS.items():
        print(f"  {g:22s} {''.join('#' if x else '.' for x in m)} {100 * m.mean():.0f} % of the stride", flush=True)
    t0 = time.time()
    with Pool(WORKERS, initializer=build_worker) as pool:
        study = optuna.create_study(direction="minimize", sampler=optuna.samplers.TPESampler(seed=20261211))
        ones = dict(hip_gc=1., hip_ghyp=1., knee_gc=1., knee_ghyp=1., rect_hipf=1., rect_kneee=1., rect_rf=1., ham_kneef=1., ham_hipe=1., ham_mn=1.,
                    gas_kneef=1., gas_mn=1., pair_inh=1., kneee_vas=1., hipf_iliacus=1., ank_gc=1., ank_ghyp=1., ank_pf_mn=1., ank_df_mn=1., kneee_ham=0., kneee_glut=0.)
        seeds = [dict(ones, hip_nap=0., knee_nap=0., ank_nap=0., nap_tau=.5, nap_eb=2., rgf_rect=0., rge_ham=0., kneef_bifemsh=1.,
                      kneee_ham=0., kneee_glut=0.)]
        earlier = OUT / "tune_timing_t1.jsonl"            # the best settings of the first search start the second one
        if earlier.exists():
            rows = sorted((json.loads(x) for x in earlier.read_text(encoding="utf-8").splitlines() if x.strip()), key=lambda r: r["value"])
            for k, r in enumerate(rows[:3]):
                seeds.append(dict(r["params"], kneee_ham=0. if k < 2 else 1.5, kneee_glut=0. if k < 2 else 1.5))
        for s in seeds:
            study.enqueue_trial(s)
        cap = os.environ.get("TUNE_CAP", "23:59")
        reason, done = None, 0
        while not reason:
            trials = [study.ask() for _ in range(min(WORKERS, NTRIALS - done))]
            # the suggestions are made here; a queued seed returns its fixed values
            params = [{k: t.suggest_float(k, lo, hi) for k, (lo, hi) in DISTS.items()} for t in trials]
            results = pool.map(evaluate, params)
            for t, p, r in zip(trials, params, results):
                study.tell(t, r["value"])
                r.update(trial=f"timing_{t.number:04d}", number=t.number, params=p)
                with LOG.open("a", encoding="utf-8") as f:
                    f.write(json.dumps(plain(r)) + "\n")
            done = sum(1 for t in study.trials if t.value is not None)      # queued seeds that have not run do not count
            rows = sorted((dict(number=t.number, value=t.value, params=t.params) for t in study.trials if t.value is not None), key=lambda r: r["value"])
            BEST.write_text(json.dumps(dict(finished=done, time=time.strftime("%H:%M:%S"), best=rows[:10]), indent=1), encoding="utf-8")
            print(f"{time.strftime('%H:%M:%S')} {done} trials, best {rows[0]['value']:.3f} (trial {rows[0]['number']}); {(time.time() - t0) / 60:.1f} min", flush=True)
            if STOP.exists():
                reason = "E4 stop file"
            elif rows[0]["value"] <= E1:
                reason = f"E1 best {rows[0]['value']:.3f}"
            elif done >= NTRIALS or time.strftime("%H:%M") >= cap:
                reason = "E3 trial count or cap time"
            elif done >= 300:
                old = [t.value for t in study.trials if t.value is not None and t.number <= done - 151]
                if old and rows[0]["value"] > .97 * min(old):
                    reason = "E2 no 3 % improvement over the last 150 trials"
        (OUT / f"ESCAPE_timing_{STUDY}.txt").write_text(f"{time.strftime('%H:%M:%S')} {reason} after {done} trials\n", encoding="utf-8")
        print("BEST", json.dumps(rows[0]), reason, flush=True)
