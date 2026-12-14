"""Do the pattern cells have the rhythm cells' persistent-sodium current? (read only)"""
import sys
sys.path.insert(0, "D:/temp/biw2l_lumbar_campaign_dec10/neural")
import compile_network as CN
import numpy as np
n, m, d = CN.build(contra_fraction=.5, stage=1, hip_input=0.)
c = n.compiled
inner = vars(c.c)
print("compiled fields:", {k: (getattr(v, "shape", None) or type(v).__name__) for k, v in list(inner.items())[:60]})
N = len(n.names)
for k, v in inner.items():
    if hasattr(v, "shape") and v.size == N and v.ndim == 1:
        print(f"  {k:16s}", {name: round(float(v[n.idx[name]]), 4) for name in ("RG_E_r", "RG_F_r", "PF_KNEE-E_r", "PF_KNEE-F_r", "PF_IN_KNEE-F_r", "MN_vas_int_r")})
for k, v in inner.items():
    if np.isscalar(v) or (hasattr(v, "shape") and v.size <= 3):
        print("  scalar", k, v)
print("cell parameters (arrays are per compiled cell)")
keys = ["c_m", "g_m", "V_rest", "time_factor_membrane"]
for k in keys:
    v = inner[k]
    print(f"  {k:22s}", {name: round(float(v[n.idx[name]]), 4) for name in ("RG_E_r", "RG_F_r", "PF_KNEE-E_r", "PF_KNEE-F_r", "PF_IN_KNEE-F_r", "MN_vas_int_r")})
for k in [x for x in inner if x.startswith(("g_ion", "e_ion", "pow_", "slope_", "k_", "e_a", "e_b", "e_c", "tau_max"))]:
    v = inner[k]
    vals = [round(float(v[0, n.idx[name]]), 4) for name in ("RG_E_r", "PF_KNEE-E_r", "PF_IN_KNEE-F_r", "MN_vas_int_r")]
    if len(set(vals)) > 1 or k in ("g_ion", "e_ion"):
        print(f"  {k:22s}", vals)
