"""Carry a deafferented timing design into coupled trials on the body.

    D:\\Anaconda\\envs\\myo\\python.exe to_coupled.py <timing jsonl> <stage list, e.g. 1,2> <tag> <trial number> [trial number ...]

Writes <tag>.json, a spec for launch.py: one trial per timing design and stage, copied from the replay configuration of
that stage (stage 1 air with sensory input off, stage 2 air with sensory input on, stage 4 supported stepping). The
design's synapse factors go to experiment.edge_scale, its new synapses to experiment.leg_edges with their absolute
conductances, and its pattern cells' own rhythm to experiment.own_rhythm.
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
ARGV = sys.argv[:]
HERE = Path(__file__).resolve().parent
rows = {r["number"]: r for r in (json.loads(x) for x in Path(ARGV[1]).read_text(encoding="utf-8").splitlines() if x.strip())}
stages = ARGV[2].split(",")
tag = ARGV[3]
sys.argv = [sys.argv[0], "x", "1", "1"]           # the search module reads its own arguments at import
sys.path.insert(0, str(HERE))
import tune_timing as T  # noqa: E402

NEW = {"rgf_rect": ("RG_F_", "PF_BI_JOINT_RECT_", .4), "rge_ham": ("RG_E_", "PF_BI_JOINT_HAM_", .4),
       "kneee_ham": ("PF_KNEE-E_", "PF_BI_JOINT_HAM_", .4),
       "kneee_glut": ("PF_KNEE-E_", ("MN_glut_max1_", "MN_glut_max2_", "MN_glut_max3_"), .1)}
NAP_PREFIX = {"hip_nap": "PF_HIP-", "knee_nap": "PF_KNEE-", "ank_nap": "PF_FUNC_ANKLE_Z_"}

spec = []
for number in [int(x) for x in ARGV[4:]]:
    p = rows[number]["params"]
    exp = {"edge_scale": [], "leg_edges": [], "own_rhythm": []}
    for key, pairs in T.GROUPS.items():
        if key in NEW:
            continue
        for pre, post in pairs:
            for q in (post if isinstance(post, tuple) else (post,)):
                exp["edge_scale"].append([pre, q, round(float(p[key]), 6), ""])
    for key, (pre, post, base) in NEW.items():
        if p.get(key, 0.) * base > 1e-6:
            for q in (post if isinstance(post, tuple) else (post,)):
                for side in ("l", "r"):
                    exp["leg_edges"].append([pre + side, q + side, round(float(p.get(key, 0.) * base), 6), ""])
    for key, prefix in NAP_PREFIX.items():
        if p[key] > .02:
            exp["own_rhythm"].append([prefix, round(float(T.NAP_G * p[key]), 6), round(float(T.TAU * p["nap_tau"]), 6), round(float(p["nap_eb"]), 6)])
    for stage in stages:
        spec.append({"name": f"c{stage}_{tag}{number:04d}", "source": str(HERE / "runs" / f"rp_s{stage}" / "config.json"), "exp": exp})
out = HERE / f"{tag}.json"
out.write_text(json.dumps(spec, indent=1), encoding="utf-8")
print(out, len(spec), "trials:", [s["name"] for s in spec])
