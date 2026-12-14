"""Opt-in local transfer analysis for deterministic nonspiking neural circuits."""
from .network import Network, Gate, Channel, load_network, from_json, from_native, from_sns
from .reduction import Linearization, Transfer, s
from .report import save

