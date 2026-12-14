"""Add the 'endo' mode to phase_design.py: pattern cells receive the rhythm cells' persistent-sodium current."""
from pathlib import Path

p = Path(r"D:/temp/queue_20261211/combo/phase_design.py")
s = p.read_text(encoding="utf8")


def sub(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:50])
    s = s.replace(old, new)


sub('FAST = len(sys.argv) > 2 and sys.argv[2] == "fast"',
    'MODE = sys.argv[2] if len(sys.argv) > 2 else ""\n'
    'FAST = MODE == "fast"\n'
    'ENDO = MODE == "endo"  # pattern cells get the rhythm cells\' persistent-sodium current (Deng 2022, Table A1)')
sub("# settle from a fixed kick, then reuse that state for every grid point",
    "if ENDO:\n"
    "    src = n.idx['RG_E_r']\n"
    "    for key in [x for x in dir(c.c) if x.startswith(('g_ion', 'e_ion', 'pow_', 'slope_', 'k_', 'e_a', 'e_b', 'e_c', 'tau_max'))]:\n"
    "        for p_ in PAIRS.values():\n"
    "            for cell in p_['pf']:\n"
    "                getattr(c.c, key)[0, n.idx[cell]] = getattr(c.c, key)[0, src]\n"
    "    for p_ in PAIRS.values():\n"
    "        for cell in p_['pf']:\n"
    "            c.c.c_m[n.idx[cell]] = c.c.c_m[src]\n"
    "    print('pattern cells given the rhythm cells persistent-sodium current and capacitance', flush=True)\n"
    "# settle from a fixed kick, then reuse that state for every grid point")
sub("GHYP = [.35, .5, .7, 1., 1.4, 2., 2.8] if not FAST else [.5, 1., 2.]",
    "GHYP = [.35, .5, .7, 1., 1.4, 2., 2.8] if not FAST else [.5, 1., 2.]\n"
    "if ENDO:\n"
    "    GC = [.02, .05, .1, .15, .25, .4, .6, 1.]\n"
    "    GHYP = [.08, .12, .18, .25, .35, .5, .7, 1.]")
sub('        return dict(locked=False, note="rhythm onsets %d, pattern onsets %d" % (len(te), len(pe)))',
    '        return dict(locked=False, note="rhythm onsets %d, pattern onsets %d" % (len(te), len(pe)), bursts_per_cycle=len(pe) / max(1, len(te)), pf_e_peak_mV=float(pf_e.max()))')
sub("                pf_e_peak_mV=float(pf_e.max()), rg_e_peak_mV=float(rg_e.max()))",
    "                pf_e_peak_mV=float(pf_e.max()), rg_e_peak_mV=float(rg_e.max()), bursts_per_cycle=len(pe) / max(1, len(te)))")
sub('print(f"\\n== {name}: pattern-onset lead in percent of the rhythm cycle (negative = earlier than the rhythm cell); * = not locked")',
    'print(f"\\n== {name}: pattern-onset lead in percent of the rhythm cycle (negative = earlier than the rhythm cell); * = not locked, value = bursts per rhythm cycle")')
sub('f"{r.get(\'lead_on_pct\', float(\'nan\')):7.1f}" for r in row))',
    'f"{r.get(\'lead_on_pct\', r.get(\'bursts_per_cycle\', float(\'nan\'))):7.1f}" for r in row))')
p.write_text(s, encoding="utf8")
print("patched")
