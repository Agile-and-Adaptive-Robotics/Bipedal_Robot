r"""AnimatLab's linear Hill-type muscle, computed once per physics step (source: AnimatLab public source,
LinearHillMuscle.cpp CalculateTension, LengthTensionGain.cpp, SigmoidGain.cpp, commit c5b23f8898513582afb7891eb994a7bd40a89f08).

Once per physics step, with L the polyline length through the attachment points:
    v        = (L - L_prev) / dt
    TL       = max(0, 1 - ((L - L0) / Lwidth)^2)
    Act      = b / (1 + exp(c (a - Vm))) + d                  in newtons, Vm in volts
    dT/dt    = (Kse / B) (Kpe (L - L0) + B v - (1 + Kpe / Kse) Tint + TL Act)
    Tint    <- Tint + dT/dt dt                               (explicit Euler, as AnimatLab)
    tension  = min(max(Tint, 0), MaximumTension)
The tension goes to the MuJoCo motor of the muscle's tendon, so the body feels it along the attachment polyline. The
motor has gear -1: in MuJoCo a positive force on a tendon makes it longer, and a tension has to shorten it.
Tint keeps negative values (a slack muscle rebuilds tension with the same time constant), as in the source.

`stimulus` is the value placed in Vm. Mode "vm": volts from the caller. Mode "linear": a fraction in [0, 1]
times b (the rule the earlier port used, activation = V / 5 mV). The mode is a modelling choice and the runner
states which one it used.

Usage inside a physics loop (every physics step, before mj_step):
    muscles = AnimatlabMuscles(model, table)          # table = w2l_li_muscles.json["muscles"]
    muscles.apply(data, stimulus, dt)                 # writes data.ctrl, returns the tensions
"""
from __future__ import annotations

import numpy as np


def length_tension(L, L0, Lwidth):
    return np.maximum(0.0, 1.0 - ((L - L0) / Lwidth) ** 2)


def sigmoid(v, a, b, c, d):
    return b / (1.0 + np.exp(c * (a - v))) + d


def euler_step(L, v, act, Tint, Kse, Kpe, B, L0, Lwidth, Tmax, dt):
    """One explicit Euler step of AnimatLab's equation. Returns (new internal tension, applied tension)."""
    Tdot = (Kse / B) * (Kpe * (L - L0) + B * v - (1.0 + Kpe / Kse) * Tint + length_tension(L, L0, Lwidth) * act)
    Tnew = Tint + Tdot * dt
    return Tnew, np.minimum(np.maximum(Tnew, 0.0), Tmax)


def limit_tension(L, act, Kse, Kpe, L0, Lwidth, Tmax):
    """Value the equation settles to at constant L and act (zero velocity)."""
    return np.minimum(np.maximum((Kse / (Kse + Kpe)) * (Kpe * (L - L0) + length_tension(L, L0, Lwidth) * act), 0.0), Tmax)


class AnimatlabMuscles:
    def __init__(self, model, table, mode="vm"):
        import mujoco
        self.model = model
        self.mode = mode
        self.names = [r["name"] for r in table]
        self.act = np.array([mujoco.mj_name2id(model, mujoco.mjtObj.mjOBJ_ACTUATOR, n) for n in self.names])
        self.ten = np.array([mujoco.mj_name2id(model, mujoco.mjtObj.mjOBJ_TENDON, r["tendon"]) for r in table])
        assert (self.act >= 0).all() and (self.ten >= 0).all(), "a muscle of the table is missing in the model"
        gear = np.array([float(model.actuator_gear[a, 0]) for a in self.act])
        assert (gear == -1.0).all(), ("muscle motors need gear -1 (a positive force on a tendon makes it longer in MuJoCo, a tension "
                                      "shortens it); gears found", gear.tolist())
        for k, src in (("Kse", "Kse"), ("Kpe", "Kpe"), ("B", "B"), ("L0", "L0"), ("Lw", "Lwidth"), ("Tmax", "Tmax"),
                       ("a", "sigmoid_a"), ("b", "sigmoid_b"), ("c", "sigmoid_c"), ("d", "sigmoid_d")):
            setattr(self, k, np.array([float(r[src]) for r in table]))
        self.reset()

    def reset(self):
        self.Tint = np.zeros(len(self.names))
        self.T = np.zeros(len(self.names))
        self.Act = np.zeros(len(self.names))
        self.Lprev = None
        self.L = np.zeros(len(self.names))

    def activation(self, stimulus):
        """Force of the stimulus-tension curve for each muscle."""
        if self.mode == "vm":
            return sigmoid(stimulus, self.a, self.b, self.c, self.d)
        if self.mode == "linear":
            return np.clip(stimulus, 0.0, 1.0) * self.b
        raise ValueError("mode must be 'vm' or 'linear'")

    def apply(self, data, stimulus, dt=None):
        """One AnimatLab step for every muscle from the current tendon lengths; writes data.ctrl."""
        dt = self.model.opt.timestep if dt is None else dt
        L = data.ten_length[self.ten].copy()
        v = (L - (L if self.Lprev is None else self.Lprev)) / dt
        self.Act = self.activation(stimulus)
        self.Tint, self.T = euler_step(L, v, self.Act, self.Tint, self.Kse, self.Kpe, self.B, self.L0, self.Lw, self.Tmax, dt)
        data.ctrl[self.act] = self.T
        self.L, self.Lprev = L, L
        return self.T
