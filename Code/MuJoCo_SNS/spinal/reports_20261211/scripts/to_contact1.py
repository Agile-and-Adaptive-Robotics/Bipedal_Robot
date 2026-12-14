"""Stage-4 tests of the ground-contact and type-Ib wiring, with the trunk held.

    D:\\Anaconda\\envs\\myo\\python.exe to_contact1.py

Writes contact1.json, a spec for launch.py. Every trial: stage-4 configuration of the base replay, designed timing,
in-air sensory gains of air2_063 kept off the trunk pathways, trunk-pitch rule at full drive (cap 1.0). Reference is the
earlier trial g4_cap1 (contact wiring as built).
  g4c_heelcut     opposite-heel to flexor-rhythm synapses cut (contact reaches the rhythm only through interneurons)
  g4c_heel2       the same synapses at one third (2 uS instead of 6)
  g4c_heel12      the same synapses doubled (12 uS)
  g4c_centralcut  type Ia, II, and Ib synapses onto rhythm cells, their inhibitory interneurons, and pattern cells cut;
                  the afferents keep their motor-level reflex paths
  g4c_ibflip      type-Ib synapses onto the extensor rhythm cells, the extensor pattern cells, and the inhibitory
                  interneurons made inhibitory instead of excitatory
  g4c_ibstrong    the same synapses kept excitatory and made 100 times stronger (0.185 uS each)
  g4c_ibexc50     excitatory type-Ib path from the group interneurons to the motor cells made 50 times stronger
  g4c_nosens      every sensory synapse cut: the legs run open-loop on the ground
"""
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
SKIP = ["ercspn", "intobl", "extobl", "trunk_ext", "trunk_flex"]
S4 = str(HERE / "runs" / "rp_s4" / "config.json")
base = json.loads((HERE / "runs" / "rp_s4" / "config.json").read_text(encoding="utf-8"))["experiment"]["sagittal_posture"]
rule = dict(base, cap=1.0)
a63 = json.loads((HERE / "runs" / "air2_063" / "config.json").read_text(encoding="utf-8"))["experiment"]
design = {k: a63[k] for k in ("edge_scale", "leg_edges", "own_rhythm") if k in a63}


def trial(name, extra=(), flip=None, drop_sensory=False):
    exp = dict(design, scale_skip=SKIP, sagittal_posture=rule)
    kept = [x for x in design["edge_scale"] if not (drop_sensory and x[0] in SENSORY)]
    exp["edge_scale"] = kept + [list(x) for x in extra]
    if flip:
        exp["flip_edges"] = flip
    return dict(name=name, source=S4, exp=exp)


CENTRAL = [("Ia_", "RG_"), ("II_", "RG_"), ("Ib_", "RG_"), ("Ia_", "InE_"), ("II_", "InE_"), ("Ib_", "InE_"), ("Ia_", "InF_"), ("II_", "InF_"), ("Ib_", "InF_"),
           ("Ia_", "PF_"), ("II_", "PF_"), ("Ib_", "PF_")]
IB_EXT = [("Ib_", "RG_E_"), ("Ib_", "PF_HIP-E_"), ("Ib_", "PF_KNEE-E_"), ("Ib_", "InE_")]
SENSORY = ("Ia_", "II_", "IaIN_", "IIIN_", "Ib_", "IBIN_", "IBEXC_", "IIX_", "HEEL_", "TOE_", "TOEDF_", "LOAD_", "VEST_", "AFF_", "HUNT_AF_", "BAL_", "PT_")
spec = [trial("g4c_heelcut", [["HEEL_", "RG_F_", 0., ""]]),
        trial("g4c_heel2", [["HEEL_", "RG_F_", round(2. / 6., 6), ""]]),
        trial("g4c_heel12", [["HEEL_", "RG_F_", 2., ""]]),
        trial("g4c_centralcut", [[a, b, 0., ""] for a, b in CENTRAL]),
        trial("g4c_ibflip", flip=IB_EXT),
        trial("g4c_ibstrong", [[a, b, 100., ""] for a, b in IB_EXT]),
        trial("g4c_ibexc50", [["IBEXC_", "MN_", 50., ""]]),
        trial("g4c_nosens", [[a, "", 0., ""] for a in SENSORY], drop_sensory=True)]
out = HERE / "contact1.json"
out.write_text(json.dumps(spec, indent=1), encoding="utf-8")
print(out, len(spec), "trials:", [s["name"] for s in spec])
