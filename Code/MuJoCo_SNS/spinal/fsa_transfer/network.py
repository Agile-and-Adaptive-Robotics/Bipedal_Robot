"""Nonspiking network adapters and local current balance. Units: mV, nA, µS, µF, s."""
from dataclasses import dataclass, replace
from pathlib import Path
import json
import xml.etree.ElementTree as ET

import numpy as np
from scipy.special import expit

SPINAL = Path(__file__).resolve().parents[1]
W2L = (SPINAL.parents[2] / "Neuromechanical_Models/W2L_VirtualWalker_Newer_20261031"
       / "W2L_VirtualWalker_Newer_Standalone.asim")


@dataclass(frozen=True)
class Gate:
    name: str
    midpoint: float
    slope: float
    k: float
    tau: float  # zero identifies an instantaneous gate
    power: float = 1.
    fixed: bool = False

    def steady(self, v):
        return expit(self.slope * (v - self.midpoint) - np.log(self.k))

    def seconds(self, value):
        return self.tau if self.fixed else self.tau * np.sqrt(value * (1 - value))


@dataclass(frozen=True)
class Channel:
    cell: int
    conductance: float
    reversal: float
    gates: tuple[Gate, ...]


@dataclass
class Network:
    names: list[str]
    ids: list[str]
    rest: np.ndarray
    leak: np.ndarray
    capacitance: np.ndarray
    bias: np.ndarray
    synapses: np.ndarray  # pre, post, g, low, high, reversal
    channels: list[Channel]
    operating: np.ndarray

    def __post_init__(self):
        n = len(self.names)
        if not n or len(self.ids) != n or len(set(self.ids)) != n:
            raise ValueError("Each neuron needs a unique ID")
        if not all(isinstance(x, str) and x for x in self.names + self.ids):
            raise ValueError("Neuron names and IDs must be nonempty strings")
        for a in [self.rest, self.leak, self.capacitance, self.bias, self.operating]:
            if a.shape != (n,) or not np.isfinite(a).all():
                raise ValueError("Expected one finite value per neuron")
        if np.any(self.capacitance <= 0) or np.any(self.leak < 0):
            raise ValueError("Capacitances must be positive and leak conductances nonnegative")
        syn = self.synapses
        if syn.ndim != 2 or syn.shape[1] != 6 or not np.isfinite(syn).all():
            raise ValueError("Each synapse needs six finite entries")
        if (np.any(syn[:, :2] != np.floor(syn[:, :2])) or
                np.any(syn[:, :2] < 0) or np.any(syn[:, :2] >= n)):
            raise ValueError("Synapse endpoint outside neuron array")
        if np.any(syn[:, 2] < 0) or np.any(syn[:, 4] <= syn[:, 3]):
            raise ValueError("Require g >= 0 and saturation above threshold")
        for ch in self.channels:
            if not (0 <= ch.cell < n and np.isfinite([ch.conductance, ch.reversal]).all()
                    and ch.conductance >= 0):
                raise ValueError("Invalid ionic channel")
            for g in ch.gates:
                if not (np.isfinite([g.k, g.power, g.midpoint, g.slope, g.tau]).all()
                        and g.k > 0 and g.power > 0 and g.tau >= 0):
                    raise ValueError("Invalid ionic gate")

    def index(self, key):
        if key in self.ids:
            return self.ids.index(key)
        hits = [i for i, label in enumerate(self.names) if label == key]
        if not hits:
            raise ValueError(f"Unknown neuron {key!r}. Use --list to see names and IDs.")
        if len(hits) > 1:
            raise ValueError(f"Ambiguous neuron {key!r}. Use one ID: {[self.ids[i] for i in hits]}")
        return hits[0]

    def fsa20(self):
        """Explicit redesign. Keep each gate's midpoint and reversal relative to cell rest."""
        shift = -60. - self.rest
        syn = self.synapses.copy()
        syn[:, 3:5] = [-60., -40.]
        syn[:, 5] += shift[syn[:, 1].astype(int)]
        channels = [replace(ch, reversal=ch.reversal + shift[ch.cell],
                            gates=tuple(replace(g, midpoint=g.midpoint + shift[ch.cell])
                                        for g in ch.gates)) for ch in self.channels]
        return replace(self, rest=np.full(len(self.names), -60.), synapses=syn,
                       channels=channels, operating=np.full(len(self.names), -50.))

    def linearize(self, point=None):
        """Balance voltages by constant currents, then differentiate the full dynamical system."""
        from .reduction import Linearization
        v = self.operating.copy()
        if isinstance(point, dict):
            for key, value in point.items():
                v[self.index(key)] = value
        elif point is not None:
            v = np.broadcast_to(np.asarray(point, dtype=float), v.shape).copy()
        if not np.isfinite(v).all():
            raise ValueError("Operating voltages must be finite")
        active = [(ch.cell, g) for ch in self.channels for g in ch.gates if g.tau]
        steady = np.array([g.steady(v[i]) for i, g in active])
        tau = np.array([g.seconds(y) for (_, g), y in zip(active, steady)])
        if np.any(tau <= 0):
            raise ValueError("Gate time constant vanished at this operating point")
        mass = np.r_[self.capacitance, tau]
        n = len(v)
        K = np.diag(np.r_[self.leak, np.ones(len(active))])
        pre, post, g, lo, hi, reversal = self.synapses.T
        pre, post = pre.astype(int), post.astype(int)
        corner = (g > 0) & ((v[pre] == lo) | (v[pre] == hi))
        if np.any(corner):
            src = [self.names[i] for i in np.unique(pre[corner])]
            raise ValueError(f"Undefined synaptic slope at threshold or saturation for {src}. "
                             "Choose a point strictly on one side.")
        opening = np.clip((v[pre] - lo) / (hi - lo), 0, 1)
        slopes = ((opening > 0) & (opening < 1)) / (hi - lo)
        np.add.at(K, (post, post), g * opening)
        np.add.at(K, (post, pre), -g * slopes * (reversal - v[post]))
        labels = self.names.copy()
        j = n
        for ch in self.channels:
            i = ch.cell
            vals = [gate.steady(v[i]) for gate in ch.gates]
            conductance = ch.conductance * np.prod([y**gate.power for gate, y in zip(ch.gates, vals)])
            K[i, i] += conductance
            for gate, y in zip(ch.gates, vals):
                if y == 0:
                    raise ValueError(f"Gate underflow at {self.names[i]}")
                d_idy = conductance * gate.power * (ch.reversal - v[i]) / y
                slope = gate.slope * y * (1-y)
                if gate.tau:
                    labels.append(f"{self.names[i]} / {gate.name}")
                    K[i, j] = -d_idy
                    K[j, i] = -slope
                    j += 1
                else:
                    K[i, i] -= d_idy * slope
        state = np.r_[v, steady]
        holding = -self.balance(state)[:n]
        return Linearization(self, labels, state, holding, mass, K)

    def balance(self, state):
        """Nonlinear current and gate residuals without holding current, for independent checks."""
        n = len(self.names)
        v = state[:n]
        current = self.leak * (self.rest - v) + self.bias
        src, dst, g, lo, hi, E = self.synapses.T
        src, dst = src.astype(int), dst.astype(int)
        fraction = np.clip((v[src] - lo) / (hi - lo), 0, 1)
        np.add.at(current, dst, g * fraction * (E - v[dst]))
        residual = []
        for ch in self.channels:
            i = ch.cell
            flow = ch.conductance * (ch.reversal - v[i])
            for gate in ch.gates:
                y = gate.steady(v[i])
                if gate.tau:
                    value = state[n + len(residual)]
                    residual.append(y - value)
                    y = value
                flow *= y**gate.power
            current[i] += flow
        return np.r_[current, residual]


def from_native(names, ids, params, synapses, tonic, motor_indices=()):
    """Adapt native_kernel.NativeController arrays or the fitted W2L parameter archive."""
    p = np.asarray(params, dtype=float)
    if p.shape != (len(names), 11) or not np.isfinite(p).all():
        raise ValueError("Expected the native 11-parameter neuron table")
    rest, time_ms, size, g, vm, sm, tm, vh, sh, th, E = p.T
    syn = np.asarray(synapses, dtype=float).reshape(-1, 6).copy()
    channels = []
    for i in np.flatnonzero(g):
        if tm[i] <= 0 or th[i] <= 0:
            raise ValueError("Native channel time constants must be positive")
        gates = (Gate("m", vm[i], sm[i], 1., tm[i]/1000),
                 Gate("h", vh[i], sh[i], .5, th[i]/1000))
        channels.append(Channel(i, size[i]*g[i], E[i], gates))
    # Match the older worked example's imposed operating point, independent of resting voltage.
    operating = rest + 4.75
    operating[np.asarray(motor_indices, dtype=int)] = -61.25
    net = Network(list(names), list(ids), rest, size, size*time_ms/1000,
                  np.asarray(tonic, dtype=float), syn, channels, operating)
    # The native integrator normalizes synaptic conductances by the receiving cell size.
    syn[:, 2] *= size[syn[:, 1].astype(int)]
    return net


def load_asim(path):
    root = ET.parse(path)
    modules = [m for m in root.iter("NeuralModule") if m.findtext("ModuleName") == "IntegrateFireSim"]
    if len(modules) != 1:
        raise ValueError("Expected one IntegrateFireSim neural module")
    mod = modules[0]
    cells = list(mod.iter("Neuron"))
    if (mod.findtext("HH") != "False" or mod.findtext("Cd") != "False"
            or mod.find(".//IonChannel") is not None):
        raise ValueError("Unsupported native ionic channel or pharmacological setting")
    ids = [x.findtext("ID") for x in cells]
    index = {name: i for i, name in enumerate(ids)}
    fields = ["RestingPot", "TimeConst", "Size", "GMaxCa",
              "CaActivation/MidPoint", "CaActivation/Slope", "CaActivation/TimeConstant",
              "CaDeactivation/MidPoint", "CaDeactivation/Slope", "CaDeactivation/TimeConstant"]
    params = []
    for cell in cells:
        if (cell.findtext("Enabled", "True") != "True" or float(cell.findtext("Noise", "0"))
                or float(cell.findtext("InitialThresh")) < 50):
            raise ValueError("Only enabled, deterministic nonspiking neurons are supported")
        params.append([float(cell.findtext(k)) for k in fields] + [float(mod.findtext("CaEquilPot"))])
    types = {t.findtext("ID"): t for t in mod.findall("Synapses/NonSpikingSynapses/SynapseType")}
    synapses = []
    for link in mod.iter("Connexion"):
        if link.findtext("Enabled", "True") == "False":
            continue
        if link.findtext("Type") != "1" or float(link.findtext("Delay")):
            raise ValueError("Expected instantaneous nonspiking chemical synapses")
        syn = types[link.findtext("SynapseTypeID")]
        synapses.append([index[link.findtext("SourceID")], index[link.findtext("TargetID")],
                         *[float(syn.findtext(k)) for k in ("SynAmp", "ThreshV", "SaturateV", "Equil")]])
    motor = [index[a.findtext("SourceID")] for a in root.iter("Adapter")
             if a.findtext("Type") == "NodeToPhysical" and a.findtext("SourceID") in index
             and a.findtext("Enabled", "True") == "True"]
    return from_native([c.findtext("Name") for c in cells], ids, params, synapses,
                       [float(c.findtext("TonicStimulus", "0")) for c in cells], motor)


def from_json(data):
    """Explicit circuit description. No physical parameters are inferred from layout tags."""
    if "neurons" not in data:
        raise ValueError("Expected a 'neurons' table. A diagram alone lacks membrane and synapse parameters.")
    cells = data["neurons"]
    names = [x["name"] for x in cells]
    ids = [x.get("id", x["name"]) for x in cells]
    rest = np.array([x.get("rest_mV", -60.) for x in cells], float)
    channels = []
    for i, cell in enumerate(cells):
        for ch in cell.get("channels", []):
            gates = tuple(Gate(**g) for g in ch["gates"])
            channels.append(Channel(i, ch["g_uS"], ch["E_mV"], gates))
    syn = []
    for link in data.get("synapses", []):
        i, j = ids.index(link["from"]), ids.index(link["to"])
        syn.append([i, j, link["g_uS"], link.get("low_mV", rest[i]),
                    link.get("high_mV", rest[i]+20.), link["E_mV"]])
    return Network(names, ids, rest, np.array([x["leak_uS"] for x in cells], float),
                   np.array([x["C_nF"] for x in cells], float)/1000,
                   np.array([x.get("bias_nA", 0.) for x in cells], float),
                   np.array(syn, float).reshape(-1, 6), channels,
                   np.array([x.get("point_mV", rest[i]+10.) for i, x in enumerate(cells)], float))


def load_network(path="W2L"):
    path = W2L if str(path).lower() == "w2l" else Path(path)
    if path.suffix.lower() == ".asim":
        return load_asim(path)
    if path.suffix.lower() == ".npz":
        with np.load(path, allow_pickle=False) as d:
            return from_native(d["neuron_names"], d["neuron_ids"], d["neuron_parameters"],
                               d["synapses"], d["tonic_nA"], d["motor_source"])
    if path.suffix.lower() == ".json":
        return from_json(json.loads(path.read_text(encoding="utf-8-sig")))
    raise ValueError("Supply W2L, a standalone .asim, a fitted .npz, or a circuit .json")


def from_sns(model, names=None, *, time_unit, point_mV=None):
    """Adapt a compiled SNS-Toolbox NumPy backend or the repository's SpinalNetwork.

    Specify time_unit='s' for the spinal code or 'ms' for nF-based tutorial models.
    The input is a single cell current or voltage, independent of any input mixing matrix.
    """
    if time_unit not in ("ms", "s"):
        raise ValueError("Specify 'ms' with nF or 's' with uF")
    factor = .001 if time_unit == "ms" else 1.
    c = getattr(model, "compiled", model)
    if type(c).__name__ not in ("SNS_Numpy", "SNS_NumpyFixedTau"):
        raise ValueError("Supply a supported compiled SNS NumPy backend")
    if c.spiking or c.electrical or c.electrical_rectified:
        raise ValueError("Spikes and electrical synapses are outside this circuit model")
    if names is None and hasattr(model, "net") and hasattr(model.net, "populations"):
        pops = model.net.populations
        if all(p["number"] == 1 for p in pops):
            names = [p["name"] for p in pops]
    if names is None and hasattr(model, "idx"):
        names = sorted(model.idx, key=model.idx.get)
    if names is None or len(names) != len(c.V_rest):
        raise ValueError("Provide one name per neuron in compiled order")
    ids = [f"cell-{i}" for i in range(len(names))]
    post, pre = np.nonzero(c.g_max_non)
    ij = (post, pre)
    syn = np.column_stack((pre, post, c.g_max_non[ij], c.e_lo[ij], c.e_hi[ij], c.del_e[ij]))
    channels = []
    if c.gated:
        for layer, j in zip(*np.nonzero(c.g_ion)):
            gates = []
            for key in "abc":
                def field(name):
                    return float(getattr(c, name+"_"+key)[layer, j])
                if field("pow") == 0:
                    continue
                tau = 0 if key == "a" else field("tau_max")*factor
                if key != "a" and tau <= 0:
                    raise ValueError("Invalid gate time constant")
                fixed = key == "b" and type(c).__name__ == "SNS_NumpyFixedTau"
                gates.append(Gate(f"{key}{layer}", field("e"), field("slope"),
                                  field("k"), tau, field("pow"), fixed))
            channels.append(Channel(int(j), c.g_ion[layer,j], c.e_ion[layer,j], tuple(gates)))
    rest = np.asarray(c.V_rest, float).copy()
    if point_mV is None:
        point = rest.copy()
        for k in np.unique(pre):
            windows = syn[pre == k, 3:5]
            point[k] = np.median(windows.mean(axis=1))
    else:
        point = np.broadcast_to(np.asarray(point_mV, float), rest.shape).copy()
    return Network(list(names), ids, rest, c.g_m.astype(float), c.c_m.astype(float)*factor,
                   c.i_b.astype(float), syn, channels, point)

