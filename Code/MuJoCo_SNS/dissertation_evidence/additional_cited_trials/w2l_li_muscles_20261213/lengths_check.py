"""Scratch: muscle lengths against resting lengths at Li's default pose, in the verbatim test model and the port (read-only)."""
import json, sys
import mujoco
import numpy as np
tab = json.load(open(r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\w2l_li\w2l_li_muscles.json", encoding="utf-8"))["muscles"]
for path, label in ((r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\w2l_li\w2l_li.xml", "relabel (first build)"), (r"D:\temp\w2l_li_muscles_20261213\w2l_verbatim_test.xml", "verbatim"), (r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\w2l_mujoco\w2l_ground.xml", "port")):
    m = mujoco.MjModel.from_xml_path(path)
    d = mujoco.MjData(m)
    mujoco.mj_forward(m, d)
    rows = []
    for r in tab:
        t = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_TENDON, r["tendon"])
        L = float(d.ten_length[t]) if t >= 0 else float("nan")
        rows.append("%s %.3f/%.3f" % (r["name"].replace("_L", "").replace("_stance", "st").replace("_swing", "sw"), L, r["L0"]))
    print("%-22s %s" % (label, "  ".join(rows[:6])))
    print("%-22s %s" % ("", "  ".join(rows[6:])))
