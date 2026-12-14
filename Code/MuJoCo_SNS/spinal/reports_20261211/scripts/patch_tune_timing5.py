"""tune_timing.py: biarticular muscles count at one joint each; two new routes from the knee-extensor pattern cell."""
from pathlib import Path
import json

p = Path(r"D:\temp\queue_20261211\combo\tune_timing.py")
s = p.read_text(encoding="utf8")


def sub(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:70])
    s = s.replace(old, new)


sub('''    "hip flexors": ["MN_iliacus_", "MN_psoas_", "MN_rect_fem_", "MN_sar_", "MN_tfl_", "MN_grac_"],
    "hip extensors": ["MN_glut_max1_", "MN_glut_max2_", "MN_glut_max3_", "MN_semimem_", "MN_semiten_", "MN_bifemlh_"],
    "knee extensors": ["MN_vas_med_", "MN_vas_int_", "MN_vas_lat_", "MN_rect_fem_"],
    "knee flexors": ["MN_bifemsh_", "MN_semimem_", "MN_semiten_", "MN_bifemlh_", "MN_med_gas_", "MN_lat_gas_"],''',
    '''    "hip flexors": ["MN_iliacus_", "MN_psoas_", "MN_sar_", "MN_tfl_", "MN_grac_"],
    "hip extensors": ["MN_glut_max1_", "MN_glut_max2_", "MN_glut_max3_", "MN_semimem_", "MN_semiten_", "MN_bifemlh_"],
    "knee extensors": ["MN_vas_med_", "MN_vas_int_", "MN_vas_lat_", "MN_rect_fem_"],
    "knee flexors": ["MN_bifemsh_"],''')
sub("it. Hip angle positive = flexed, knee negative = flexed, ankle positive = dorsiflexed. Biarticular muscles count at both joints.",
    "it. Hip angle positive = flexed, knee negative = flexed, ankle positive = dorsiflexed. A biarticular muscle counts at one\n"
    "joint: the hamstrings at the hip, rectus femoris at the knee, the gastrocnemii at the ankle.")
sub('''    "ank_df_mn": [("PF_FUNC_ANKLE_Z_N_", ("MN_tib_ant_", "MN_ext_dig_", "MN_ext_hal_"))],
}''',
    '''    "ank_df_mn": [("PF_FUNC_ANKLE_Z_N_", ("MN_tib_ant_", "MN_ext_dig_", "MN_ext_hal_"))],
    "kneee_ham": [("PF_KNEE-E_", "PF_BI_JOINT_HAM_")],
    "kneee_glut": [("PF_KNEE-E_", "MN_glut_max")],
}''')
sub('''    "ank_gc": (.15, 2.), "ank_ghyp": (.25, 2.8), "ank_nap": (0., 1.), "ank_pf_mn": (1., 40.), "ank_df_mn": (.3, 2.),''',
    '''    "ank_gc": (.15, 2.), "ank_ghyp": (.25, 2.8), "ank_nap": (0., 1.), "ank_pf_mn": (1., 40.), "ank_df_mn": (.3, 2.),
    "kneee_ham": (0., 3.), "kneee_glut": (0., 3.),''')
sub('''            for side in ("l", "r"):
                for s, t in (("RG_F_", "PF_BI_JOINT_RECT_"), ("RG_E_", "PF_BI_JOINT_HAM_")):
                    if (self.idx[s + side], self.idx[t + side]) not in existing:
                        self.net.add_connection(BN._syn(0.4, True), s + side, t + side)''',
    '''            for side in ("l", "r"):
                for s, t, g in (("RG_F_", "PF_BI_JOINT_RECT_", 0.4), ("RG_E_", "PF_BI_JOINT_HAM_", 0.4),
                                ("PF_KNEE-E_", "PF_BI_JOINT_HAM_", 0.4), ("PF_KNEE-E_", "MN_glut_max1_", 0.1),
                                ("PF_KNEE-E_", "MN_glut_max2_", 0.1), ("PF_KNEE-E_", "MN_glut_max3_", 0.1)):
                    if (self.idx[s + side], self.idx[t + side]) not in existing:
                        self.net.add_connection(BN._syn(g, True), s + side, t + side)''')
sub('''Deng 2023's alternative of feeding the biarticular layers from the rhythm cells directly (0 = not used).''',
    '''Deng 2023's alternative of feeding the biarticular layers from the rhythm cells directly (0 = not used), and two routes
from the knee-extensor pattern cell to the hamstring layer (base 0.4 uS) and to the gluteus maximus cells (base 0.1 uS),
which let the hip extensors start in late swing, where that cell already fires.''')
a = s.index("        seeds = [dict(ones, hip_nap=0.")
b = s.index("        for s in seeds:")
s = s[:a] + '''        seeds = [dict(ones, hip_nap=0., knee_nap=0., ank_nap=0., nap_tau=.5, nap_eb=2., rgf_rect=0., rge_ham=0., kneef_bifemsh=1.,
                      kneee_ham=0., kneee_glut=0.)]
        earlier = OUT / "tune_timing_t1.jsonl"            # the best settings of the first search start the second one
        if earlier.exists():
            rows = sorted((json.loads(x) for x in earlier.read_text(encoding="utf-8").splitlines() if x.strip()), key=lambda r: r["value"])
            for k, r in enumerate(rows[:3]):
                seeds.append(dict(r["params"], kneee_ham=0. if k < 2 else 1.5, kneee_glut=0. if k < 2 else 1.5))
''' + s[b:]
sub('''ank_gc=1., ank_ghyp=1., ank_pf_mn=1., ank_df_mn=1.)''', '''ank_gc=1., ank_ghyp=1., ank_pf_mn=1., ank_df_mn=1., kneee_ham=0., kneee_glut=0.)''')
p.write_text(s, encoding="utf8")
print("patched")
