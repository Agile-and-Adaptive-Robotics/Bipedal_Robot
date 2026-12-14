"""tune_timing.py: the parameter application becomes its own function, so other tools can apply one design."""
from pathlib import Path

p = Path(r"D:/temp/queue_20261211/combo/tune_timing.py")
s = p.read_text(encoding="utf8")
old_head = '''def evaluate(p):
    c, u, edges, base, pf, keys, ion0, rgion, cells, state, drives, col, rg = (K[k] for k in
        ("c", "u", "edges", "base", "pf", "keys", "ion0", "rgion", "cells", "state", "drives", "col", "rg"))
    c.gmax[:] = base'''
new_head = '''def apply(p):
    """Put one design's synapse factors, new synapses and pattern-cell currents on the worker's network."""
    c, u, edges, base, pf, keys, ion0, rgion, cells, state, drives, col, rg = (K[k] for k in
        ("c", "u", "edges", "base", "pf", "keys", "ion0", "rgion", "cells", "state", "drives", "col", "rg"))
    c.gmax[:] = base'''
assert s.count(old_head) == 1, s.count(old_head)
s = s.replace(old_head, new_head)
old_tail = '''    c.c.g_max_non[c.post, c.pre] = c.gmax
    for x, s in zip(("V", "V_last", "b_gate", "b_gate_last", "c_gate", "c_gate_last"), (state[0], state[0], state[1], state[1], state[2], state[2])):
        getattr(c.c, x)[:] = s
    z = np.empty((SETTLE + MEASURE, len(cells)))'''
new_tail = '''    c.c.g_max_non[c.post, c.pre] = c.gmax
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
    z = np.empty((SETTLE + MEASURE, len(cells)))'''
assert s.count(old_tail) == 1, s.count(old_tail)
s = s.replace(old_tail, new_tail)
p.write_text(s, encoding="utf8")
print("patched")
