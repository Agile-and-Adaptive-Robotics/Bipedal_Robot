"""Shift soma firing and reset voltages together in the November mechanism."""
import math

from summarize_gait_dynamic import TimingZeroSFA


class ThresholdReadout(TimingZeroSFA):
    def __init__(self, inner, names, configuration, rg_offset, population_size=16, pf_offset=0.0):
        super().__init__(inner, names, configuration, population_size=population_size)
        self.configuration["rg_offset_mV"] = float(rg_offset)
        self.offset = self.is_rg.astype(float) * rg_offset
        if pf_offset:
            self.configuration["pf_offset_mV"] = float(pf_offset)
            self.offset[~self.is_rg] = pf_offset
        # The existing passage-time inverse and soma kernel solve for w=V-d.
        # The physical NaP activation/inactivation curves and reversals stay
        # fixed. Only the spiking thresholds, resets, and low-support floor
        # move by d in physical voltage.
        self.lv -= self.offset[:, None]
        for field in (2, 7, 10, 12):  # rest, activation V, inactivation V, E_Na
            self.params[:, field] -= self.offset

    def synaptic_drive(self, gs, ge):
        # Sum g*(E-V) in the soma's translated voltage frame.
        return ge - gs * self.offset

    def proxy_voltage(self):
        return super().proxy_voltage() + self.offset


class FilteredThresholdReadout(ThresholdReadout):
    """Low-pass the spike-derived RG signal before its outgoing synapses."""

    def __init__(
        self, inner, names, configuration, rg_offset, population_size, filter_s, pf_offset=0.0
    ):
        super().__init__(inner, names, configuration, rg_offset, population_size, pf_offset)
        self.configuration["rg_output_filter_s"] = filter_s
        self.output_gain = -math.expm1(-inner.c.dt / filter_s)
        self.filtered_voltage = super().proxy_voltage()

    def proxy_voltage(self):
        return self.filtered_voltage

    def advance_proxy(self):
        observed = super().proxy_voltage()
        rg = self.is_rg
        self.filtered_voltage[rg] += self.output_gain * (observed[rg] - self.filtered_voltage[rg])
        self.filtered_voltage[~rg] = observed[~rg]
        return self.filtered_voltage

    def export_state(self):
        state = super().export_state()
        state["filtered_voltage"] = self.filtered_voltage.copy()
        return state

    def import_state(self, state):
        super().import_state(state)
        self.filtered_voltage[:] = state["filtered_voltage"]
