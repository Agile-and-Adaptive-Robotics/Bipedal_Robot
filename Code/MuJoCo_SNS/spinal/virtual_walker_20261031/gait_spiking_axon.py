"""An ionic dendrite drives LIF axons. Their counts or timed spikes drive synapses."""
import math
import json

import numpy as np
from numba import njit

from gait_central_spiking import central_populations
from gait_spiking_reflex import raw_restore, raw_snapshot
from sparse_pairwise_eval import SparsePairwiseForward


@njit(cache=True)
def advance_axons(membranes, voltage, counts, dt, tau, carrier, gain, stamps=None, tick_s=0.):
    """Exact LIF evolution with reset at zero and threshold at one mV.

    Drive is constant during one physical step. For target frequency f, the
    equilibrium voltage is 1/(1-exp(-1/(tau*f))). Only threshold crossings
    reach the decoder. Each soma retains its own membrane between steps.
    """
    clipped = 0
    decay = math.exp(-dt / tau)
    for node in range(len(voltage)):
        requested = carrier + gain * voltage[node]
        clipped += int(requested < 1.0)
        period = 1.0 / max(1.0, requested)
        drive = -1.0 / math.expm1(-period / tau)
        emitted = 0
        for cell in range(membranes.shape[1]):
            start = membranes[node, cell]
            end = drive + (start - drive) * decay
            if end >= 1.0:
                crossing = tau * math.log1p((1.0 - start) / (drive - 1.0))
                remaining = max(0.0, dt - crossing)
                later = int(remaining / period)
                emitted += 1 + later
                if stamps is not None:
                    if later >= stamps.shape[2]:
                        raise ValueError("Timestamp buffer cannot represent this firing rate")
                    for event in range(1 + later):
                        stamps[node, cell, event] = round((crossing + event * period) / tick_s)
                end = -drive * math.expm1(-(remaining - later * period) / tau)
            membranes[node, cell] = end
        counts[node] = emitted
    return clipped


@njit(cache=True)
def decode_timestamps(stamps, relative, decoded, dt, tau, carrier, gain, tick_s):
    """Infer a held LIF drive from labeled spikes, without access to soma or dendrite voltages.

    At the start of a bin, actual axon voltages are U+d[i] with common unknown U.
    At each first crossing at t, 1+expm1(t/tau)-d[i] = U + E*expm1(t/tau).
    Two distinct times identify E. Reset subtraction updates d solely from events.
    Both E and U can change between bins. Absolute simulation state is never read.
    """
    decay = math.exp(-dt / tau)
    fallbacks = 0
    for node in range(len(decoded)):
        n = 0
        mean_x = 0.
        mean_d = 0.
        variance = 0.
        covariance = 0.
        count = 0
        for cell in range(relative.shape[1]):
            tick = stamps[node, cell, 0]
            d = relative[node, cell]
            if tick >= 0:
                x = math.expm1(tick * tick_s / tau)
                n += 1
                dx = x - mean_x
                mean_x += dx / n
                mean_d += (d - mean_d) / n
                variance += dx * (x - mean_x)
                covariance += dx * (d - mean_d)
            d *= decay
            for event in range(stamps.shape[2]):
                tick = stamps[node, cell, event]
                if tick < 0:
                    break
                d -= math.exp((tick * tick_s - dt) / tau)
                count += 1
            relative[node, cell] = d
        drive = 1. - covariance / variance if n >= 2 and variance > 1e-16 else 0.
        if drive > 1.:
            rate = -1. / (tau * math.log1p(-1. / drive))
        else:
            rate = count / (dt * relative.shape[1])
            fallbacks += 1
        decoded[node] = (rate - carrier) / gain
        relative[node] -= np.mean(relative[node])
    return fallbacks


class SpikingAxons:
    """Population-rate alternative to the November single-compartment reset."""

    def __init__(self, inner, names, population_size, filter_ms=0.0, membrane_tau_s=.05, timestamp_us=0.):
        if type(inner) is not SparsePairwiseForward:
            raise ValueError("This axon implementation requires the sparse chemical backend")
        if not isinstance(population_size, int) or population_size < 2:
            raise ValueError("At least two axons per population are required")
        self.inner = inner
        self.indices, self.is_rg = central_populations(inner.c, names)
        self.dt = inner.c.dt
        if (
            self.dt != 0.002
            or inner.c.spiking
            or inner.c.electrical
            or inner.c.electrical_rectified
        ):
            raise ValueError("Expected the 2 ms graded chemical model")
        if not np.isfinite(membrane_tau_s) or membrane_tau_s <= 0:
            raise ValueError("Axonal membrane time must be finite and positive")
        self.tau, self.carrier, self.gain = membrane_tau_s, 180.0, 12.0
        if not np.isfinite(filter_ms) or filter_ms < 0.0:
            raise ValueError("Filter time must be finite and nonnegative")
        self.memory = math.exp(-1000 * self.dt / filter_ms) if filter_ms else 0.0
        self.configuration = dict(
            architecture="ionic_dendrite_lif_axon",
            cells=population_size,
            membrane_tau_s=self.tau,
            carrier_Hz=self.carrier,
            slope_Hz_per_mV=self.gain,
            count_window_s=self.dt,
            rg_filter_ms=filter_ms,
        )
        self.V = inner.c.V.copy()
        # Stratify phases once at rest. They then evolve freely and are never rephased.
        initial_phase = (np.arange(population_size) + 0.5) / population_size
        initial = np.expm1(-initial_phase / (self.carrier * self.tau)) / np.expm1(
            -1.0 / (self.carrier * self.tau)
        )
        self.lv = np.tile(initial, (len(self.indices), 1))
        for row in np.flatnonzero(self.V[self.indices]):
            rate = max(1.0, self.carrier + self.gain * self.V[self.indices[row]])
            self.lv[row] = np.expm1(-initial_phase / (rate * self.tau)) / np.expm1(
                -1.0 / (rate * self.tau)
            )
        self.counts = np.zeros(len(self.indices), dtype=np.int64)
        self.total_counts = np.zeros_like(self.counts)
        self.floor_hits = 0
        self.block_transmission = False
        if not np.isfinite(timestamp_us) or timestamp_us < 0.:
            raise ValueError("Timestamp resolution must be finite and nonnegative")
        self.tick_s = timestamp_us * 1e-6
        if self.tick_s:
            ticks = self.dt / self.tick_s
            if not 2 <= ticks < 2**31 or not np.isclose(ticks, round(ticks), rtol=0., atol=1e-6):
                raise ValueError("Use a timestamp grid that partitions a host step")
            self.configuration["timestamp_us"] = timestamp_us
            self.configuration["decoder"] = "within_step_LIF_event_times"
            # Initialize from the specified phase distribution only, at startup.
            self.relative = self.lv - self.lv.mean(axis=1, keepdims=True)
            self.stamps = np.empty((*self.lv.shape, 4), dtype=np.int32)
            self.decoded_times = np.empty(len(self.indices))
            self.fallbacks = 0

    def __getattr__(self, name):
        return getattr(self.inner, name)

    def export_state(self):
        state = raw_snapshot(self.inner)
        state.update(
            axon_profile=np.array(json.dumps(self.configuration, sort_keys=True)),
            axon_indices=self.indices.copy(),
            axon_roles=self.is_rg.copy(),
            axon_blocked=np.array(self.block_transmission),
            axon_floor_hits=np.array(self.floor_hits),
        )
        for name in ("V", "lv", "counts", "total_counts"):
            state["axon_" + name] = getattr(self, name).copy()
        if self.tick_s:
            state["axon_relative"] = self.relative.copy()
            state["axon_fallbacks"] = np.array(self.fallbacks)
        return state

    def import_state(self, state):
        if (
            str(state["axon_profile"]) != json.dumps(self.configuration, sort_keys=True)
            or not np.array_equal(state["axon_indices"], self.indices)
            or not np.array_equal(state["axon_roles"], self.is_rg)
        ):
            raise ValueError("Saved axon configuration differs from this controller")
        raw_restore(self.inner, state)
        for name in ("V", "lv", "counts", "total_counts"):
            np.copyto(getattr(self, name), state["axon_" + name])
        self.block_transmission = bool(state["axon_blocked"])
        self.floor_hits = int(state["axon_floor_hits"])
        if self.tick_s:
            np.copyto(self.relative, state["axon_relative"])
            self.fallbacks = int(state["axon_fallbacks"])

    def forward(self, x=None):
        # Incoming chemical gates use last step's rate estimates. The original
        # ionic equations integrate the physical dendrites inside this network.
        self.inner.forward(x, presynaptic=self.V)
        dendrite = self.inner.c.V
        if self.tick_s:
            self.stamps.fill(-1)
            self.floor_hits += advance_axons(self.lv, dendrite[self.indices], self.counts, self.dt,
                    self.tau, self.carrier, self.gain, self.stamps, self.tick_s)
        else:
            self.floor_hits += advance_axons(
                self.lv, dendrite[self.indices], self.counts, self.dt, self.tau, self.carrier, self.gain
            )
        self.total_counts += self.counts
        previous = self.V[self.indices] if self.memory else None
        self.V[:] = dendrite
        if self.tick_s:
            if self.block_transmission:
                self.stamps.fill(-1)
            self.fallbacks += decode_timestamps(self.stamps, self.relative, self.decoded_times,
                         self.dt, self.tau, self.carrier, self.gain, self.tick_s)
            decoded = self.decoded_times
        else:
            count = 0 if self.block_transmission else self.counts
            decoded = (
                np.broadcast_to(count, self.counts.shape) / (self.dt * self.lv.shape[1]) - self.carrier
            ) / self.gain
        if self.memory:
            r = self.is_rg
            decoded[r] += self.memory * (previous[r] - decoded[r])
        self.V[self.indices] = decoded
        if self.inner.output_onehot:
            np.take(self.V, self.inner.oq, out=self.inner.output_values)
            self.inner.c.outputs = self.inner.output_values
        else:
            self.inner.c.outputs = self.inner.c.output_voltage_connectivity @ self.V
        return self.inner.c.outputs
