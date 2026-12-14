"""Compare the body of Li's original AnimatLab project with the walker project the MuJoCo port was made from.

    D:\\Anaconda\\python.exe -I compare_aproj.py <make_w2l_mjcf.py> <Li aproj> <W2L aproj> <out json>
Read only. Uses the port's own parser (imported by path; its main() is not called).
"""
import importlib.util
import json
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
spec = importlib.util.spec_from_file_location("mk", sys.argv[1])
mk = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mk)


def snapshot(path):
    m = mk.parse_aproj(path)
    bodies = {b.name: b for b in m["bodies"]}
    out = {"aproj": path, "timestep": m["timestep"], "gravity": m["gravity"], "boxes": {}, "joints": {}, "muscles": {}}
    for b in m["bodies"]:
        if b.type == "Box":
            out["boxes"][b.name] = {"mass_kg": b.mass_kg, "lwh_al": [round(x, 6) for x in b.lwh],
                                    "pos_world_al": [round(x, 5) for x in b.p_world],
                                    "R_world": [[round(x, 5) for x in row] for row in b.R_world],
                                    "freeze": b.freeze, "collision": b.collision}
        if b.joint is not None:
            j = b.joint
            pw = mk.vadd(b.p_world, mk.mat_vec(b.R_world, j["pos_local_al"]))
            out["joints"][j["name"]] = {"child_body": b.name,
                                        "pos_local_al": [round(x, 6) for x in j["pos_local_al"]],
                                        "world_al": [round(x, 5) for x in pw],
                                        "axis_world_al": [round(x, 5) for x in [j["R_local_al"][i][0] for i in range(3)]],
                                        "lower_deg": j["lower_deg"], "upper_deg": j["upper_deg"]}
    att = m["attachments"]
    for mu in m["muscles"]:
        names = [att[a].name if a in att else "?" for a in mu["attach_ids"]]
        ends = [att[a].p_world if a in att else None for a in mu["attach_ids"]]
        L = sum(mk.vnorm(mk.vsub(ends[i + 1], ends[i])) for i in range(len(ends) - 1)) if all(ends) else None
        out["muscles"][mu["name"]] = {"attachments": names, "max_tension": mu["max_tension"], "kse": mu["kse"],
                                      "kpe": mu["kpe"], "B": mu["B"], "L0": mu["resting_length"], "lwidth": mu["lwidth"],
                                      "length_in_rest_pose": round(L, 5) if L else None,
                                      "stimulus": {"a": mu["st_a"], "b": mu["st_b"], "c": mu["st_c"], "d": mu["st_d"]}}
    out["springs"] = [{"name": s["name"], "natural_length": s["natural_length"], "stiffness": s["stiffness"],
                       "damping": s["damping"]} for s in m["springs"]]
    return out


A = snapshot(sys.argv[2])
B = snapshot(sys.argv[3])
json.dump({"li": A, "w2l": B}, open(sys.argv[4], "w", encoding="utf-8"), indent=1)

print("Li  :", A["aproj"])
print("W2L :", B["aproj"])
print("timestep Li %s W2L %s ; gravity Li %s W2L %s" % (A["timestep"], B["timestep"], A["gravity"], B["gravity"]))
tot = lambda S: sum(v["mass_kg"] for v in S["boxes"].values())
print("total mass kg: Li %.4f  W2L %.4f" % (tot(A), tot(B)))


def cmp(section, keys_a, keys_b, label):
    print("\n== %s: Li %d, W2L %d" % (label, len(keys_a), len(keys_b)))
    only_a = sorted(set(keys_a) - set(keys_b))
    only_b = sorted(set(keys_b) - set(keys_a))
    print("   only in Li:", only_a)
    print("   only in W2L:", only_b)
    same, diff = 0, []
    for k in sorted(set(keys_a) & set(keys_b)):
        if keys_a[k] == keys_b[k]:
            same += 1
        else:
            fields = [f for f in keys_a[k] if keys_a[k][f] != keys_b[k].get(f)]
            diff.append((k, fields))
    print("   identical: %d ; different: %d" % (same, len(diff)))
    for k, fields in diff:
        for f in fields:
            print("     %-22s %-16s Li=%s  W2L=%s" % (k, f, keys_a[k][f], keys_b[k][f]))


cmp("boxes", A["boxes"], B["boxes"], "rigid boxes (mass, size, rest position, rest orientation, frozen, collision)")
cmp("joints", A["joints"], B["joints"], "joints (position, axis, limits)")
print("\n== springs: Li", A["springs"], " W2L", B["springs"])
print("\n== muscles Li (name, attachments, tension, L0, lwidth, kse, kpe, B, rest length)")
for k, v in A["muscles"].items():
    print("   %-18s %s" % (k, v))
print("\n== muscles W2L")
for k, v in B["muscles"].items():
    print("   %-18s %s" % (k, v))
