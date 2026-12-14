"""Print compact config differences: for each path, top-level scalar keys that differ from the reference and the experiment block."""
import json, sys
ref = json.loads(open(r"D:/temp/queue_20261210/connected_true/cs_all_010.json", encoding="utf8").read())
skip = {"integrated_fsa_profile", "local_profile", "experiment"}
def flat(d, p=""):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict): out.update(flat(v, p + k + "."))
        else: out[p + k] = v
    return out
r = flat({k: v for k, v in ref.items() if k not in skip})
for path in sys.argv[1:]:
    d = json.loads(open(path, encoding="utf8").read())
    e = d.pop("experiment", {})
    f = flat({k: v for k, v in d.items() if k not in skip})
    print("==", path.replace("\\", "/").split("runs/")[-1].replace("\\", "/").split("support_transfer/")[-1])
    print("  differs from cs_all_010:", {k: (r.get(k), v) for k, v in f.items() if r.get(k) != v})
    print("  missing vs ref:", [k for k in r if k not in f])
    print("  experiment:", json.dumps(e, separators=(",", ":")))
