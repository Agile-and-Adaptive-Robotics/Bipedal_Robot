"""tune_timing.py: drive scaled by its own modulation, and the switch-off voltage of the pattern cells' persistent sodium."""
from pathlib import Path
p = Path(r"D:/temp/queue_20261211/combo/tune_timing.py")
s = p.read_text(encoding="utf8")


def sub(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:70])
    s = s.replace(old, new)


sub('"knee_gc": (.15, 2.), "knee_ghyp": (.25, 2.8), "knee_nap": (0., 1.), "nap_tau": (.15, 1.),',
    '"knee_gc": (.15, 2.), "knee_ghyp": (.25, 2.8), "knee_nap": (0., 1.), "nap_tau": (.05, 1.), "nap_eb": (0., 2.),')
sub('hip_nap and knee_nap scale its conductance (12 uS at 1), nap_tau scales its inactivation time constant (0.631 s at 1).',
    'hip_nap and knee_nap scale its conductance (12 uS at 1), nap_tau scales its inactivation time constant (0.631 s at 1),\n'
    'nap_eb sets the voltage at which it half-inactivates (2 mV in the rhythm cells; a lower value lets a driven cell switch\n'
    'itself off, which is what ends a burst early).')
sub('''            top = float(D[keep].max())
            d = D / top if top > 1e-9 else np.zeros(len(z))''',
    '''            lo, hi = float(D[keep].min()), float(D[keep].max())
            d = (D - lo) / (hi - lo) if hi - lo > 1e-9 else np.zeros(len(z))      # timing of the modulation
            top = hi - lo''')
sub('''                setk("tau_max_b", cell, TAU * p["nap_tau"])''',
    '''                setk("tau_max_b", cell, TAU * p["nap_tau"])
                setk("e_b", cell, p["nap_eb"])''')
sub('''        seeds = [dict(ones, hip_nap=0., knee_nap=0., nap_tau=.5, rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=1., knee_nap=1., nap_tau=1., rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.5, knee_nap=.5, nap_tau=.5, rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.3, knee_nap=.3, nap_tau=.3, rgf_rect=.3, rge_ham=.3, kneef_bifemsh=.3, rect_rf=3., ham_hipe=10.)]''',
    '''        seeds = [dict(ones, hip_nap=0., knee_nap=0., nap_tau=.5, nap_eb=2., rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.5, knee_nap=.5, nap_tau=.3, nap_eb=2., rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.5, knee_nap=.5, nap_tau=.3, nap_eb=.5, rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.25, knee_nap=.25, nap_tau=.2, nap_eb=1., rgf_rect=.3, rge_ham=.3, kneef_bifemsh=.3, rect_rf=3., ham_hipe=10.)]''')
p.write_text(s, encoding="utf8")
print("patched")
