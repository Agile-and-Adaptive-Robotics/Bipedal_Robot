"""Save the names of every rhythm, pattern, posture and bank cell for the combined model's recording option."""
import json, sys
sys.path.insert(0, r"D:/temp/biw2l_lumbar_campaign_dec10/neural")
import compile_network as CN

n, m, d = CN.build(contra_fraction=.5, stage=2, hip_input=0.)
names = [x for x in n.names if x.startswith(("PF_", "RG_", "HUNT_BANK_", "In", "HEEL", "TOE"))]
open(r"D:/temp/queue_20261211/combo/cell_names.json", "w").write(json.dumps(names))
print(len(names), "cells recorded; bank cells:", len([x for x in names if x.startswith("HUNT_BANK_")]))
