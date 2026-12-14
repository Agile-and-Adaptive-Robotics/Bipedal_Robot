from pathlib import Path
p = Path(r"D:/temp/queue_20261211/combo/tune_timing.py")
s = p.read_text(encoding="utf8")


def sub(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:70])
    s = s.replace(old, new)


# groups: biarticular muscles count at both of their joints; ankle pair knobs
sub('''    "hip flexors": ["MN_iliacus_", "MN_psoas_"], "hip extensors": ["MN_glut_max1_", "MN_glut_max2_", "MN_glut_max3_"],''',
    '''    "hip flexors": ["MN_iliacus_", "MN_psoas_", "MN_rect_fem_", "MN_sar_", "MN_tfl_", "MN_grac_"],
    "hip extensors": ["MN_glut_max1_", "MN_glut_max2_", "MN_glut_max3_", "MN_semimem_", "MN_semiten_", "MN_bifemlh_"],''')
sub('''    "rgf_rect": (0., .8), "rge_ham": (0., .8),''',
    '''    "rgf_rect": (0., .8), "rge_ham": (0., .8),
    "ank_gc": (.15, 2.), "ank_ghyp": (.25, 2.8), "ank_nap": (0., 1.), "ank_pf_mn": (1., 40.), "ank_df_mn": (.3, 2.),''')
sub('''    "hipf_iliacus": [("PF_HIP-F_", ("MN_iliacus_", "MN_psoas_"))],
}''',
    '''    "hipf_iliacus": [("PF_HIP-F_", ("MN_iliacus_", "MN_psoas_"))],
    "ank_gc": [("RG_E_", "PF_FUNC_ANKLE_Z_P_"), ("RG_F_", "PF_FUNC_ANKLE_Z_N_")],
    "ank_ghyp": [("PF_FUNC_ANKLE_Z_P_", "PF_IN_FUNC_ANKLE_Z_"), ("PF_IN_FUNC_ANKLE_Z_", "PF_FUNC_ANKLE_Z_")],
    "ank_pf_mn": [("PF_FUNC_ANKLE_Z_P_", ("MN_soleus_", "MN_tib_post_", "MN_flex_dig_", "MN_flex_hal_"))],
    "ank_df_mn": [("PF_FUNC_ANKLE_Z_N_", ("MN_tib_ant_", "MN_ext_dig_", "MN_ext_hal_"))],
}''')
sub('''NAP, NAP_G, TAU = {"hip": "hip_nap", "knee": "knee_nap"}, 12.0, 0.63137''',
    '''NAP, NAP_G, TAU = {"hip": "hip_nap", "knee": "knee_nap", "ank": "ank_nap"}, 12.0, 0.63137''')
# ankle windows: the stance dorsiflexion (4 to 46 %) is braked by the plantarflexors, as the knee yield is by the extensors
sub('''    knee_flex &= ~yield_
    return {"hip flexors": vel["hip"] > 0, "hip extensors": vel["hip"] <= 0, "knee extensors": ~knee_flex, "knee flexors": knee_flex,
            "ankle plantarflexors": vel["ankle"] <= 0, "ankle dorsiflexors": vel["ankle"] > 0}''',
    '''    knee_flex &= ~yield_
    ank_df = (vel["ankle"] > 0) & (ph > 63)              # the ankle's stance dorsiflexion is braked by the plantarflexors
    return {"hip flexors": vel["hip"] > 0, "hip extensors": vel["hip"] <= 0, "knee extensors": ~knee_flex, "knee flexors": knee_flex,
            "ankle plantarflexors": ~ank_df, "ankle dorsiflexors": ank_df}''')
sub('''belongs to the extensors, which brake it. Hip angle positive = flexed, knee negative = flexed, ankle positive = dorsiflexed.''',
    '''belongs to the extensors, which brake it, and the ankle's stance dorsiflexion (to 63 %) to the plantarflexors, which brake
it. Hip angle positive = flexed, knee negative = flexed, ankle positive = dorsiflexed. Biarticular muscles count at both joints.''')
sub('''    pf = {"hip": [n.idx[f"PF_HIP-{ph}_{s}"] for s in ("l", "r") for ph in ("E", "F")],
          "knee": [n.idx[f"PF_KNEE-{ph}_{s}"] for s in ("l", "r") for ph in ("E", "F")]}''',
    '''    pf = {"hip": [n.idx[f"PF_HIP-{ph}_{s}"] for s in ("l", "r") for ph in ("E", "F")],
          "knee": [n.idx[f"PF_KNEE-{ph}_{s}"] for s in ("l", "r") for ph in ("E", "F")],
          "ank": [n.idx[f"PF_FUNC_ANKLE_Z_{ph}_{s}"] for s in ("l", "r") for ph in ("P", "N")]}''')
sub('''    for cell in pf["hip"] + pf["knee"]:              # persistent sodium of the pattern cells (Deng 2022, Table A1)''',
    '''    for cell in pf["hip"] + pf["knee"] + pf["ank"]:   # persistent sodium of the pattern cells (Deng 2022, Table A1)''')
sub('''    for joint in ("hip", "knee"):
        if p[NAP[joint]] > .02:''',
    '''    for joint in ("hip", "knee", "ank"):
        if p[NAP[joint]] > .02:''')
sub('''                    gas_kneef=1., gas_mn=1., pair_inh=1., kneee_vas=1., hipf_iliacus=1.)''',
    '''                    gas_kneef=1., gas_mn=1., pair_inh=1., kneee_vas=1., hipf_iliacus=1., ank_gc=1., ank_ghyp=1., ank_pf_mn=1., ank_df_mn=1.)''')
sub('''        seeds = [dict(ones, hip_nap=0., knee_nap=0., nap_tau=.5, nap_eb=2., rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.5, knee_nap=.5, nap_tau=.3, nap_eb=2., rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.5, knee_nap=.5, nap_tau=.3, nap_eb=.5, rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.25, knee_nap=.25, nap_tau=.2, nap_eb=1., rgf_rect=.3, rge_ham=.3, kneef_bifemsh=.3, rect_rf=3., ham_hipe=10.)]''',
    '''        seeds = [dict(ones, hip_nap=0., knee_nap=0., ank_nap=0., nap_tau=.5, nap_eb=2., rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.5, knee_nap=.5, ank_nap=.5, nap_tau=.3, nap_eb=2., rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.5, knee_nap=.5, ank_nap=.5, nap_tau=.3, nap_eb=.5, rgf_rect=0., rge_ham=0., kneef_bifemsh=1.),
                 dict(ones, hip_nap=.25, knee_nap=.25, ank_nap=.25, nap_tau=.2, nap_eb=1., rgf_rect=.3, rge_ham=.3, kneef_bifemsh=.3, rect_rf=3., ham_hipe=10.)]''')
p.write_text(s, encoding="utf8")
print("patched")
