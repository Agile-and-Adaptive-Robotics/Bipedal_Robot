"""Hand-set variants of one timing design: what makes the hip extensors start in late swing.

    D:\\Anaconda\\envs\\myo\\python.exe variants.py <timing jsonl> <trial number>

Runs the design as it is and five variants on the deafferented network and prints, for the right leg, the drive profile
of the hip extensors, hip flexors, knee extensors and knee flexors with the miss and spill of each.
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
ARGV = sys.argv[:]
sys.argv = [sys.argv[0], "variants", "1", "1"]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tune_timing as T  # noqa: E402

rows = {r["number"]: r for r in (json.loads(x) for x in Path(ARGV[1]).read_text(encoding="utf-8").splitlines() if x.strip())}
base = rows[int(ARGV[2])]["params"]
VARIANTS = [
    ("as found", {}),
    ("ham + glut routes strong, pair inhibition x0.3", dict(kneee_ham=3., kneee_glut=3., pair_inh=.3)),
    ("ham + glut routes strong only", dict(kneee_ham=3., kneee_glut=3.)),
    ("strong, pair inhibition x0.3, rectus less from knee-extensor", dict(kneee_ham=3., kneee_glut=3., pair_inh=.3, rect_kneee=.2)),
    ("strong, pair inhibition x0.3, no direct rhythm to hamstring", dict(kneee_ham=3., kneee_glut=3., pair_inh=.3, rge_ham=0.)),
    ("strong, pair inhibition x0.3, hamstring from knee-flexor off", dict(kneee_ham=3., kneee_glut=3., pair_inh=.3, ham_kneef=.3)),
]
T.build_worker()
for label, change in VARIANTS:
    p = dict(base, **change)
    r = T.evaluate(p)
    print(f"\n{label}: score {r['value']:.3f} {r['bad']}")
    for g in ("hip extensors", "hip flexors", "knee extensors", "knee flexors"):
        v = r["parts"][g + " r"]
        print(f"  {g:16s} miss {v['miss']:.2f} spill {v['spill']:.2f} | drive {r['info'][g + ' r']}")
print("  human            hip extensors " + "".join("#" if x else "." for x in T.MASKS["hip extensors"]))
print("  human            hip flexors   " + "".join("#" if x else "." for x in T.MASKS["hip flexors"]))
