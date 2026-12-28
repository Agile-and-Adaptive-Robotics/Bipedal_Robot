"""Scratch: parsed frame and size of Li's box bodies through the port parser (read-only)."""
import os, sys
import numpy as np
np.set_printoptions(precision=3, suppress=True)
sys.path.insert(0, r"D:\GitHub\Bipedal_Robot\Code\MuJoCo_SNS\spinal\w2l_mujoco")
import make_w2l_mjcf as G
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
m = G.parse_aproj(r"D:\GitHub\Bipedal_Robot\Neuromechanical_Models\Li Model\walk tester rearranged.aproj")
for b in m["bodies"]:
    if b.type == "Box":
        print("%-16s LWH %s  from_matrix %s  pos_check_dev %.2e rot_check_dev %.2e" % (b.name, tuple(round(v, 4) for v in b.lwh), b.from_matrix, b.pos_check_dev, b.rot_check_dev))
        print("   R_al", b.R_al[0], b.R_al[1], b.R_al[2], " pos_al", np.round(b.pos_al, 4).tolist(), " parent", b.parent.name if b.parent else None)
