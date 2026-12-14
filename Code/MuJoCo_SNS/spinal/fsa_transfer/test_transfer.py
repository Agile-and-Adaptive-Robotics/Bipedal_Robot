"""Algebraic, nonlinear-derivative, and adapter regressions. No mechanical trial."""
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import sympy as sy

from . import from_json, load_network, from_sns, save, s
from .inverse import hill_inverse, force_targets
from .network import W2L

EXAMPLE = Path(__file__).with_name("example.json")


class CircuitTests(unittest.TestCase):
    def test_known_feedback(self):
        t = load_network(EXAMPLE).linearize().transfer("RG", "MN")
        # Manually eliminate the Renshaw voltage from the two coupled equations.
        expected = (1.2*1.8)/((.01*s+1.4)*(.005*s+1.85+.75**2/(.005*s+1.25)))
        for z in (0, 1j, 100j):
            self.assertAlmostEqual(t.evaluate(z), complex(expected.subs(s, z)))
            self.assertAlmostEqual(t.full(z), t.evaluate(z))
            self.assertAlmostEqual(complex(t.rational().subs(s, z)), t.full(z))
            self.assertAlmostEqual(complex(t.symbolic().subs(t.values).subs(s, z)), t.full(z))

    def test_gate_and_self_synapse(self):
        data = json.loads(EXAMPLE.read_text())
        data["synapses"].append(dict(data["synapses"][0], to="RG"))
        data["neurons"][0]["channels"] = [dict(g_uS=.18, E_mV=10, gates=[
            dict(name="a", slope=.2, midpoint=-41, k=1, tau=0, power=2),
            dict(name="h", slope=-.1, midpoint=-50, k=.5, tau=.12, fixed=True)])]
        q = from_json(data).linearize()
        self.assertLess(q.check_jacobian(), 1e-6)
        t = q.transfer("RG", "MN", "current")
        self.assertIn(4, t.active)
        self.assertAlmostEqual(t.evaluate(10j), t.full(10j))

    def test_corner_and_saturation(self):
        n = load_network(EXAMPLE)
        with self.assertRaisesRegex(ValueError, "slope"):
            n.linearize({"RG": -60})
        for v in [-80, -30]:
            q = n.linearize({"RG": v})
            q.check_jacobian()
            t = q.transfer("RG", "MN")
            self.assertEqual(t.evaluate(0), 0)
            self.assertEqual(t.full(0), 0)
            self.assertEqual(q.transfer("RG", "RG").evaluate(3j), 1)
            self.assertEqual(q.transfer("RG", "RG", "current").evaluate(0), 1)

    def test_ids(self):
        d = dict(neurons=[dict(name="X", id=i, C_nF=5, leak_uS=1) for i in ("A", "B")])
        n = from_json(d)
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            n.index("X")
        self.assertEqual(n.index("B"), 1)
        with self.assertRaisesRegex(ValueError, "Unknown"):
            n.index("bad")

    def test_sns(self):
        from sns_toolbox.networks import Network
        from sns_toolbox.neurons import NonSpikingNeuron
        from sns_toolbox.connections import NonSpikingSynapse
        net = Network()
        for name in ["X", "Y"]:
            net.add_neuron(NonSpikingNeuron(membrane_capacitance=5, membrane_conductance=1,
                                            resting_potential=-60), name=name)
        net.add_connection(NonSpikingSynapse(max_conductance=1, reversal_potential=-20,
                                             e_lo=-60, e_hi=-40), "X", "Y")
        model = net.compile(dt=.1, backend="numpy")
        q = from_sns(model, ["X", "Y"], time_unit="ms", point_mV=-50).linearize()
        alias = SimpleNamespace(net=net, compiled=model, idx={"X":0, "Y":1, "alias":1})
        self.assertEqual(from_sns(alias, time_unit="ms").names, ["X", "Y"])
        self.assertAlmostEqual(q.transfer("X", "Y").evaluate(5j), 1.5/(1.5+.005*5j))
        self.assertAlmostEqual(q.transfer("X", "Y", "current").full(5j),
                               1.5/((1.5+.005*5j)*(1+.005*5j)))

    def test_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            t = load_network(EXAMPLE).linearize().transfer("RG", "MN")
            stats = save(t, tmp, EXAMPLE)
            self.assertLess(stats["max_polynomial_error"], 1e-10)
            self.assertEqual(stats["denominator_degree"], 3)
            self.assertTrue((Path(tmp)/"single_expression.txt").exists())

    def test_inverse(self):
        muscle = dict(resting_length=1, kpe=10, kse=100, lwidth=.5, maximum_tension=50,
                      B=10, stimulus=[-.06, 20., 100., 0])
        val, = hill_inverse(muscle, [0,0,1,0], 1, 10, velocity_m_s=.2, force_rate_N_s=10)
        self.assertAlmostEqual(val, -60)
        with self.assertRaises(ValueError):
            hill_inverse(muscle, [0,0,1,0], 1, 0)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"data.npz"
            a = np.ones((4,1))*.25
            np.savez(path, t=np.arange(4)*.5, acts=a, tension_N=4*a, act_names=["muscle"],
                     passive_actuator_force_N=a*0, full_actuator_force_N=a*0-4,
                     vertical_grf_N=np.array([[0],[100],[0],[100]]), calcaneus_sides=["r"],
                     calcaneus_x_m=np.array([[0],[.2],[0],[.3]]), res_norm=np.zeros(4))
            self.assertIsNone(force_targets(path,tmp)["strides"][0]["stride_length_m"])
            self.assertAlmostEqual(force_targets(path,tmp,belt_speed=1)["strides"][0]["stride_length_m"],1.1)

    @unittest.skipUnless(W2L.exists(), "W2L standalone export unavailable")
    def test_native_w2l(self):
        net = load_network()
        q = net.linearize()
        self.assertEqual(len(q.state), 156)
        self.assertLess(q.check_jacobian(), 1e-7)
        for drive, expected in [("voltage", .5190596294564813), ("current", .5719679769225399)]:
            t = q.transfer("R RG flx", "R Knee MN flx", drive)
            self.assertAlmostEqual(t.evaluate(0).real, expected, places=12)
            self.assertIn("R Knee MN flx RE", [q.labels[k] for k in t.active])
            self.assertAlmostEqual(t.full(2j*np.pi), t.evaluate(2j*np.pi))
        redesigned = net.fsa20()
        self.assertEqual(redesigned.rest.min(), -60)
        self.assertEqual(net.rest.min(), -100)


if __name__ == "__main__":
    unittest.main()

