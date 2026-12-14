"""Rank a finished or running deafferented timing search and show each best trial against the human windows.

    D:\\Anaconda\\envs\\myo\\python.exe rank_timing.py <tune_timing jsonl> [how many]

Prints the trial count, how many reached the escape level, and for the best trials: score parts, the synapse factors,
and for the right leg the drive profile of each muscle group ('#' = above half of its modulation) under the human
window of the same group.
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
source, howmany = Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 8
sys.argv = [sys.argv[0], "rank", "1", "1"]            # the search module reads its own arguments at import
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "combo"))
import tune_timing as T  # noqa: E402

rows = [json.loads(x) for x in source.read_text(encoding="utf-8").splitlines() if x.strip()]
rows.sort(key=lambda r: r["value"])
print(f"{len(rows)} finished trials; {sum(r['value'] <= T.E1 for r in rows)} at or below the escape level {T.E1}; best {rows[0]['value']:.3f}")
print("escape files:", [p.name + ": " + p.read_text(encoding='utf-8').strip() for p in sorted(source.parent.glob("ESCAPE_timing_*.txt"))])
for r in rows[:howmany]:
    q = r["params"]
    print(f"\n{r['trial']}  score {r['value']:.3f} (timing {r['timing']:.3f}, weak {r['weak']:.2f}, penalty {r['penalty']:.1f}) {r['bad']}")
    print("  rhythm->pattern x" + ", ".join(f"{q[k]:.2f}" for k in ("hip_gc", "knee_gc", "ank_gc")) + " | pair inhibition x" + ", ".join(f"{q[k]:.2f}" for k in ("hip_ghyp", "knee_ghyp", "ank_ghyp")))
    print("  own rhythm x" + ", ".join(f"{q[k]:.2f}" for k in ("hip_nap", "knee_nap", "ank_nap")) + f", time constant x{q['nap_tau']:.2f}, switch-off voltage {q['nap_eb']:.2f} mV"
          + " | rhythm->biarticular uS " + ", ".join(f"{q[k]:.2f}" for k in ("rgf_rect", "rge_ham")))
    print("  biarticular layers: rectus from hip-flexor x%.2f, from knee-extensor x%.2f, to motor x%.2f | hamstring from knee-flexor x%.2f, from hip-extensor x%.2f, to motor x%.2f"
          " | gastroc from knee-flexor x%.2f, to motor x%.2f | pair inhibition x%.2f" % tuple(q[k] for k in ("rect_hipf", "rect_kneee", "rect_rf", "ham_kneef", "ham_hipe", "ham_mn", "gas_kneef", "gas_mn", "pair_inh")))
    print("  pattern->motor: knee-extensor to vasti x%.2f, knee-flexor to short biceps x%.2f, hip-flexor to iliacus x%.2f | ankle: plantarflexor to motor x%.1f, dorsiflexor to motor x%.2f"
          % tuple(q[k] for k in ("kneee_vas", "kneef_bifemsh", "hipf_iliacus", "ank_pf_mn", "ank_df_mn")))
    if "info" in r:
        print(f"  period {r['info'].get('period r')} s")
        for g, m in T.MASKS.items():
            v = r["parts"].get(g + " r")
            print(f"  {g:22s} miss {v['miss']:.2f} spill {v['spill']:.2f} weak {v['weak']:.2f} | drive {r['info'][g + ' r']} | human {''.join('#' if x else '.' for x in m)}")
