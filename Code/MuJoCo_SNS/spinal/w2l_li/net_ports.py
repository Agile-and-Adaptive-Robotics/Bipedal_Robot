r"""Static listing of the bilateral RG circuit Ben chose (his 10-18 connectome, template "bilateralrg2"): ports,
muscle outputs, neuron names, census. Nothing is stepped forward in time.

    D:\Anaconda\envs\myo\python.exe -I net_ports.py
"""
import io
import os
import sys

os.environ.setdefault("CONDA_PREFIX", sys.prefix)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "w2l_cpg"))
sys.path.insert(0, os.path.join(HERE, "..", "w2l_mujoco"))
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

import build_w2l_net as BW  # noqa: E402

net = BW.build(template_key="bilateralrg2", ib_ports=True)
print("neurons %d, synapses %d, inputs %d, muscle outputs %d" % (len(net.idx), net.n_synapses, len(net.inputs), len(net.muscle_outputs)))
print("ports:")
for p in net.inputs:
    print("   %-28s -> %s" % (p, net.port_targets[p]))
print("muscle outputs (label -> motor neuron):")
for m, mn in net.muscle_outputs.items():
    print("   %-24s <- %s" % (m, mn))
print("neurons by type prefix:")
import collections
c = collections.Counter(k.split()[0] for k in net.idx)
print("   ", dict(c))
print("all neuron labels:")
print("   ", list(net.idx))
try:
    import build_w2l_orig_net as BO
    print("MUSCLE_MAP of the port runner:", getattr(BO, "MUSCLE_MAP", None))
except Exception as e:  # noqa: BLE001
    print("no MUSCLE_MAP:", e)
print("synapses per tag:", net.synapse_counts)
