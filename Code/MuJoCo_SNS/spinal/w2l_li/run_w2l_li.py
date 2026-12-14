r"""Curriculum runs of the bilateral RG circuit on Li's walker: the corrected body (w2l_li.xml) with AnimatLab's muscle
equation in the loop. Stages as listed in Table 6.3 of Chapter 6, in the form Ben gave on 13 December.

  1   in air, deafferented: the trunk is held at standing height and raised so that no part of a leg can reach the
      ground; no sensory signal enters the circuit. Observation: rhythm and burst timing.
  4   on the ground with heel and toe contact and group Ib feedback. A vertical harness force on the trunk carries a
      chosen fraction of the weight (--support); weaning the harness is a sequence of runs with lower fractions.
  5   Ben's ruling: the harness only prevents a sideways fall. A rail acts on lateral motion, roll, and yaw of the
      trunk and applies no vertical force, so the legs carry the full weight.
Stage 2 (in air with Ia and II returned) needs input ports that the circuit does not have; it is not in this file.
Stage 3 (standing with constant postural commands) is stand_w2l_li.py.

Circuit: w2l_cpg\build_w2l_net.py, template "bilateralrg2" (Ben's connectome of 18 October, 96 neurons, 204 synapses),
imported unchanged with the twelve group Ib ports added. Neural step 2 ms, two physics steps of 1 ms each.

Motor-neuron voltage to AnimatLab stimulus. The circuit runs on a 0 to 5 mV scale and AnimatLab's curve on volts, so a
conversion is a modelling choice that Ben has not ruled on. It is a switch here:
  --map=affine   0 mV -> -0.070 V (resting) and 5 mV -> -0.030 V (full); AnimatLab's curve with Li's a and c.
  --map=linear   the rule of the earlier port: activation = clip(V / 5 mV, 0, 1) times Li's ceiling; the curve is not used.
Sensory encoding, taken from the earlier port runner so that the circuit sees what it saw there:
  heel and toe contact: current = --ctn_amp times the normal force on that pad divided by --cref, cut at --ctn_amp;
  group Ib: current = --ibnA times (tension of that muscle divided by Li's MaximumTension of it).

    D:\Anaconda\envs\myo\python.exe -I run_w2l_li.py --stage=1|4|5 --out=<folder> [--dur=20] [--map=affine|linear]
        [--te=3 --tf=4] [--kick=1] [--ctn_amp=4 --cref=50 --ibnA=1] [--support=0] [--hold=0]

Writes run_<stage>.npz, run_<stage>_summary.json and run_<stage>_report.txt in the output folder. Nothing is tuned here.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SPINAL = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(SPINAL, "w2l_cpg"))
os.environ.setdefault("CONDA_PREFIX", sys.prefix)
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

import mujoco  # noqa: E402
import build_w2l_net as BW  # noqa: E402
from animatlab_muscle import AnimatlabMuscles  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--stage", type=int, required=True, choices=(1, 4, 5))
ap.add_argument("--out", required=True)
ap.add_argument("--dur", type=float, default=20.0)
ap.add_argument("--map", default="affine", choices=("affine", "linear"))
ap.add_argument("--te", type=float, default=3.0, help="tonic drive of both rhythm extensor half-centers, nA")
ap.add_argument("--tf", type=float, default=4.0, help="tonic drive of both rhythm flexor half-centers, nA")
ap.add_argument("--kick", type=int, default=1, help="1: AnimatLab's start pulses (10 nA, 10 ms) into L RG ext and R RG flx")
ap.add_argument("--ctn_amp", type=float, default=4.0)
ap.add_argument("--cref", type=float, default=50.0)
ap.add_argument("--ibnA", type=float, default=1.0)
ap.add_argument("--support", type=float, default=0.0, help="fraction of the weight carried by a vertical harness force")
ap.add_argument("--hold", type=float, default=0.0, help="seconds during which the trunk is held at its start height and place")
ap.add_argument("--static", default=os.path.join(r"D:\temp\zcode_pass_20261212", "li_statics_w2l_li_r2"), help="static run folder (standing posture)")
A = ap.parse_args()
assert A.stage == 1 or A.support < 1.0, "a run with the whole weight on the harness is not a ground stage"
OUT = A.out
os.makedirs(OUT, exist_ok=True)
RES = json.load(open(os.path.join(A.static, "results.json"), encoding="utf-8"))
assert RES["sources"]["body_xml"].endswith("w2l_li.xml")
TAB = json.load(open(os.path.join(HERE, "w2l_li_muscles.json"), encoding="utf-8"))["muscles"]
SRC = None
DT = 0.001                       # physics step of the model
NSUB = 2                         # physics steps per neural step (2 ms)
LIFT = 0.30                      # m the trunk is raised in stage 1
DROP_END, LOW_END = 0.10, 0.60   # m: trunk drop that ends a ground run; trunk height below which a ground run has fallen
RAIL_K_Y, RAIL_K_R = 2000.0, 200.0
say = []
P = lambda s="": (say.append(s), print(s))

# ------------------------------------------------------------------------------ body
with open(os.path.join(HERE, "w2l_li.xml"), encoding="utf-8") as fh:
    SRC = fh.read()


def load(path):
    mm = mujoco.MjModel.from_xml_path(path)
    dd = mujoco.MjData(mm)
    jj = lambda n: mujoco.mj_name2id(mm, mujoco.mjtObj.mjOBJ_JOINT, n)   # noqa: E731
    bb = lambda n: mujoco.mj_name2id(mm, mujoco.mjtObj.mjOBJ_BODY, n)    # noqa: E731
    gg = lambda n: mujoco.mj_name2id(mm, mujoco.mjtObj.mjOBJ_GEOM, n)    # noqa: E731
    return mm, dd, jj, bb, gg


def set_standing(mm, dd, jj, bb, gg, on_ground):
    """The standing posture of the static analysis, trunk upright; on the ground the pads are put 1 mm above it."""
    dd.qpos[:] = 0.0
    if mm.jnt_type[0] == mujoco.mjtJoint.mjJNT_FREE:
        dd.qpos[3:7] = [math.sqrt(0.5), math.sqrt(0.5), 0.0, 0.0]
    for jn, deg in RES["reference_q_deg"].items():
        dd.qpos[mm.jnt_qposadr[jj(jn)]] = math.radians(deg)
    mujoco.mj_kinematics(mm, dd)
    if on_ground:
        dd.qpos[1] = -0.5 * (RES["body"]["ankle_lateral_m"][0] + RES["body"]["ankle_lateral_m"][1])
        mujoco.mj_kinematics(mm, dd)
        pads = [gg(n) for n in ("foot_L_contact", "toe_L_contact", "foot_R_contact", "toe_R_contact")]
        low = min(float((dd.geom_xpos[g] + dd.geom_xmat[g].reshape(3, 3) @ (np.array([a, b, k]) * mm.geom_size[g]))[2])
                  for g in pads for a in (-1, 1) for b in (-1, 1) for k in (-1, 1))
        dd.qpos[2] += 0.001 - low
    mujoco.mj_forward(mm, dd)


# the place of the trunk in the standing posture on the ground fixes where the welded trunk of stage 1 is put
m0, d0, j0, b0, g0 = load(os.path.join(HERE, "w2l_li.xml"))
set_standing(m0, d0, j0, b0, g0, True)
STAND = d0.qpos[:3].copy()
if A.stage == 1:
    xml = re.sub(r'[ \t]*<freejoint name="root"/>\s*\n', "", SRC, count=1)
    xml = re.sub(r'[ \t]*<keyframe>.*?</keyframe>\s*\n?', "", xml, flags=re.S, count=1)
    assert "freejoint" not in xml and "keyframe" not in xml
    xml, n = re.subn(r'<body name="Root" pos="[^"]*" quat="[^"]*">',
                     '<body name="Root" pos="%.6f %.6f %.6f" quat="0.70710678 0.70710678 0 0">' % (STAND[0], STAND[1], STAND[2] + LIFT), xml, count=1)
    assert n == 1
    path = os.path.join(OUT, "w2l_li_air.xml")
    open(path, "w", encoding="utf-8").write(xml)
else:
    path = os.path.join(HERE, "w2l_li.xml")
m, d, J, B, G = load(path)
JOINTS = ("hip_L", "knee_L", "ankle_L", "toe_L", "hip_R", "knee_R", "ankle_R", "toe_R")
QADR = [m.jnt_qposadr[J(j)] for j in JOINTS]
ROOT, GROUND = B("Root"), G("ground")
FREE = m.jnt_type[0] == mujoco.mjtJoint.mjJNT_FREE
for names, ct in ((("femur_L", "tibia_L", "foot_L", "toe_L", "foot_L_contact", "toe_L_contact"), 1),
                  (("femur_R", "tibia_R", "foot_R", "toe_R", "foot_R_contact", "toe_R_contact"), 2),
                  (("Root", "ground"), 3)):                      # the two legs do not collide with each other
    for nm in names:
        g = G(nm)
        m.geom_contype[g], m.geom_conaffinity[g] = ct, ct
MASS = float(m.body_mass.sum())
W = MASS * abs(m.opt.gravity[2])
PADS = {"L": (G("foot_L_contact"), G("toe_L_contact")), "R": (G("foot_R_contact"), G("toe_R_contact"))}
LIMITS = {j: np.degrees(m.jnt_range[J(j)]).tolist() for j in JOINTS if m.jnt_limited[J(j)]}

set_standing(m, d, J, B, G, FREE)
START = d.qpos.copy()
Z0, Y0, X0 = float(d.xpos[ROOT][2]), float(d.xpos[ROOT][1]), float(d.xpos[ROOT][0])
I_TRUNK = 1.5
C_Y, C_R = 2.0 * math.sqrt(RAIL_K_Y * MASS), 2.0 * math.sqrt(RAIL_K_R * I_TRUNK)

# ------------------------------------------------------------------------------ circuit and muscles
net = BW.build(template_key="bilateralrg2", ib_ports=True)
assert (len(net.idx), net.n_synapses, len(net.muscle_outputs)) == (96, 204, 12), (len(net.idx), net.n_synapses)
u = net.make_inputs()
IT = {s: (net.input_index("TONIC %s RG ext" % s), net.input_index("TONIC %s RG flx" % s)) for s in ("L", "R")}
IK = (net.input_index("Stimulus_1"), net.input_index("Stimulus_2 (10nA)"))
IH = {s: net.input_index("%s heel contact" % s) for s in ("L", "R")}
ITO = {s: net.input_index("%s toe contact" % s) for s in ("L", "R")}
LABEL = {"L Hip flx": "hip_L_swing", "L Hip ext": "hip_L_stance", "L_knee flexion": "knee_L_swing", "L_knee extension": "knee_L_stance",
         "L_ankle dorsiflexion": "ankle_L_swing", "L_ankle plantarflexion": "ankle_L_stance",
         "R Hip flx": "hip_R_swing", "R Hip ext": "hip_R_stance", "R_knee flexion": "knee_R_swing", "R_knee extension": "knee_R_stance",
         "R_ankle dorsiflexion": "ankle_R_swing", "R_ankle plantarflexion": "ankle_R_stance"}
assert set(LABEL) == set(net.muscle_outputs), "the circuit's muscle labels changed"
IB_LABEL = {"L Hip flx": "hip_L_swing", "L Hip ext": "hip_L_stance", "L Knee flx": "knee_L_swing", "L Knee ext": "knee_L_stance",
            "L Ank flx": "ankle_L_swing", "L Ank ext": "ankle_L_stance",
            "R Hip flx": "hip_R_swing", "R Hip ext": "hip_R_stance", "R Knee flx": "knee_R_swing", "R Knee ext": "knee_R_stance",
            "R Ank flx": "ankle_R_swing", "R Ank ext": "ankle_R_stance"}       # the group Ib ports carry other names
ROW = {r["name"]: i for i, r in enumerate(TAB)}
MN = np.array([net.idx[net.muscle_outputs[lab]] for lab in LABEL])        # circuit index of each motor neuron, in LABEL order
MROW = np.array([ROW[LABEL[lab]] for lab in LABEL])                       # row of that muscle in the muscle table
mus = AnimatlabMuscles(m, TAB, mode="vm" if A.map == "affine" else "linear")
IB_PORT = [[net.input_index(p) for p in net.inputs if p.startswith("PORT Ib %s " % s)] for s in ("L", "R")]
assert len(IB_PORT[0]) == 6 and len(IB_PORT[1]) == 6
# each circuit output must drive the muscle of Li's model that pulls the same way (direction read from the static run)
_t1 = {r["muscle"]: r["pulls_toward"] for r in csv.DictReader(open(os.path.join(A.static, "tables", "T1_muscles.csv"), encoding="utf-8"))}
def pulls_toward(lab):
    """Direction named by a circuit label (its muscle output or one of its group Ib ports)."""
    if "Ank" in lab or "ankle" in lab:
        return "plantarflexion" if (lab.endswith("ext") or "plantar" in lab) else "dorsiflexion"
    return "extension" if (lab.endswith("ext") or lab.endswith("extension")) else "flexion"


for lab, nm in list(LABEL.items()) + list(IB_LABEL.items()):
    assert _t1[nm] == pulls_toward(lab), (lab, nm, _t1[nm], pulls_toward(lab))


def stimulus(V):
    """AnimatLab stimulus of each muscle (row order of the muscle table) from the circuit's voltages."""
    s = np.full(len(TAB), -0.070 if A.map == "affine" else 0.0)
    vmn = V[MN]
    s[MROW] = -0.070 + 0.040 * np.clip(vmn / 5.0, 0.0, 1.0) if A.map == "affine" else np.clip(vmn / 5.0, 0.0, 1.0)
    return s


def ib_currents(T):
    """Current into each group Ib port: the muscle's tension over Li's MaximumTension, times ibnA."""
    out = {}
    for side in ("L", "R"):
        for p in IB_PORT[side]:
            lab = net.inputs[p][len("PORT Ib "):-len(" Ib")]
            r = ROW[IB_LABEL[lab]]
            out[p] = A.ibnA * float(T[r] / mus.Tmax[r])
    return out


def pad_loads():
    """Normal force in newtons on each pad, and whether anything touches the ground."""
    f = {k: 0.0 for side in PADS for k in PADS[side]}
    any_ground = 0
    res = np.zeros(6)
    for i in range(d.ncon):
        c = d.contact[i]
        g = (c.geom1, c.geom2)
        if GROUND in g:
            any_ground += 1
            other = g[1] if g[0] == GROUND else g[0]
            if other in f:
                mujoco.mj_contactForce(m, d, i, res)
                f[other] += float(res[0])
    return f, any_ground


# ------------------------------------------------------------------------------ run
N = int(round(A.dur / DT))
DEC = 10
LOG = {k: [] for k in ("t", "q", "root", "pitch", "roll", "rg", "mn", "tension", "load", "rail", "harness", "ground")}
RG = [net.idx["L RG ext"], net.idx["R RG ext"], net.idx["L RG flx"], net.idx["R RG flx"]]
ib = {p: 0.0 for side in IB_PORT for p in side}
heel_f, toe_f, ground_n, ended, min_z = {s: 0.0 for s in PADS}, {s: 0.0 for s in PADS}, 0, None, 9.0
names = list(LABEL)
for i in range(N):
    t = i * DT
    if i % NSUB == 0:
        f, ground_n = pad_loads()
        for s in ("L", "R"):
            heel_f[s], toe_f[s] = f[PADS[s][0]], f[PADS[s][1]]
            u[IH[s]] = 0.0 if A.stage == 1 else A.ctn_amp * min(heel_f[s] / A.cref, 1.0)
            u[ITO[s]] = 0.0 if A.stage == 1 else A.ctn_amp * min(toe_f[s] / A.cref, 1.0)
        if A.stage != 1:
            ib = ib_currents(mus.T)
        for p in ib:
            u[p] = ib[p]
        for s in ("L", "R"):
            u[IT[s][0]], u[IT[s][1]] = A.te, A.tf
        u[IK[0]] = u[IK[1]] = 0.0
        if A.kick and t < 0.01:
            u[IK[0]] = u[IK[1]] = 10.0
        V = net.step(u)
    mujoco.mj_fwdPosition(m, d)
    T = mus.apply(d, stimulus(V), DT)
    d.xfrc_applied[:] = 0.0
    rail = harness = 0.0
    if FREE:
        Rm = d.xmat[ROOT].reshape(3, 3)
        roll, yaw = math.atan2(Rm[1, 1], Rm[2, 1]), math.atan2(Rm[1, 0], Rm[0, 0])   # tilt of the trunk's up axis (local y) toward +y; heading
        w_w = Rm @ d.qvel[3:6]                        # angular velocity of the trunk along the world axes (free joint: local frame)
        mr = -RAIL_K_R * roll - C_R * float(w_w[0])
        my = -RAIL_K_R * yaw - C_R * float(w_w[2])
        d.xfrc_applied[ROOT, 3], d.xfrc_applied[ROOT, 5] = mr, my
        if A.stage == 5 or A.support > 0.0:
            rail = -RAIL_K_Y * float(d.xpos[ROOT][1] - Y0) - C_Y * float(d.qvel[1])
            d.xfrc_applied[ROOT, 1] = rail
        if A.stage != 5 and A.support > 0.0:
            harness = A.support * W
            d.xfrc_applied[ROOT, 2] += harness
        if t < A.hold:                                    # start-up hold: the trunk kept at its start place
            d.xfrc_applied[ROOT, 0] += 4000.0 * (X0 - float(d.xpos[ROOT][0])) - 200.0 * float(d.qvel[0])
            d.xfrc_applied[ROOT, 1] += 4000.0 * (Y0 - float(d.xpos[ROOT][1])) - 200.0 * float(d.qvel[1])
            d.xfrc_applied[ROOT, 2] += 4000.0 * (Z0 - float(d.xpos[ROOT][2])) - 200.0 * float(d.qvel[2])
    mujoco.mj_step(m, d)
    if i % DEC == 0:
        LOG["t"].append(t)
        LOG["q"].append(np.degrees(d.qpos[QADR]))
        LOG["root"].append(d.xpos[ROOT].copy())
        Rm = d.xmat[ROOT].reshape(3, 3)
        LOG["pitch"].append(math.degrees(math.atan2(Rm[0, 1], Rm[2, 1])))
        LOG["roll"].append(math.degrees(math.atan2(Rm[1, 1], Rm[2, 1])))
        LOG["rg"].append(V[RG])
        LOG["mn"].append(V[MN])
        LOG["tension"].append(T[MROW])
        LOG["load"].append([heel_f["L"], toe_f["L"], heel_f["R"], toe_f["R"]])
        LOG["rail"].append([rail, mr if FREE else 0.0, my if FREE else 0.0])
        LOG["harness"].append(harness)
        LOG["ground"].append(ground_n)
    if not np.isfinite(d.qpos).all():
        ended = (t, "non-finite state")
        break
    z = float(d.xpos[ROOT][2])
    min_z = min(min_z, z)
    if FREE and A.stage != 1 and (z < Z0 - DROP_END or z < LOW_END):
        ended = ((i + 1) * DT, "trunk dropped %.0f cm" % (DROP_END * 100) if z < Z0 - DROP_END else "trunk below %.2f m" % LOW_END)
        break
L_ = {k: np.array(v) for k, v in LOG.items()}
Tt = L_["t"]
np.savez(os.path.join(OUT, "run_%d.npz" % A.stage), **L_, joints=np.array(JOINTS), muscles=np.array(names), rg_names=np.array(
    ["L RG ext", "R RG ext", "L RG flx", "R RG flx"]), load_names=np.array(["heel L", "toe L", "heel R", "toe R"]))
Q = L_["q"]
S = {"stage": A.stage, "model": path, "circuit": "bilateralrg2 (96 neurons, 204 synapses) with 12 group Ib ports",
     "map": A.map, "knobs": {k: (v if not isinstance(v, str) else v) for k, v in vars(A).items()},
     "mass_kg": MASS, "weight_N": W, "duration_asked_s": A.dur, "duration_completed_s": float(Tt[-1]) if len(Tt) else 0.0,
     "ended_by": ended, "trunk_height_start_m": Z0 if FREE else None, "trunk_height_end_m": float(L_["root"][-1][2]) if FREE and len(Tt) else None,
     "trunk_travel_m": float(L_["root"][-1][0] - L_["root"][0][0]) if FREE and len(Tt) else None,
     "ground_contacts_logged": int(L_["ground"].max()) if len(Tt) else None,
     "harness_force_N": A.support * W if A.stage not in (1, 5) else 0.0, "rail_lateral_N_per_m": RAIL_K_Y if (A.stage == 5 and FREE) else 0.0,
     "joint_limits_deg": LIMITS}
if len(Tt):
    late = Tt >= max(Tt[-1] - 2.0, 0.0)
    S["joint_readings_deg"] = {j: {"min": float(Q[:, k].min()), "max": float(Q[:, k].max()), "end": float(Q[-1, k])} for k, j in enumerate(JOINTS)}
    S["joint_at_a_limit"] = [j for j in LIMITS if Q[:, JOINTS.index(j)].min() <= LIMITS[j][0] + 0.05 or Q[:, JOINTS.index(j)].max() >= LIMITS[j][1] - 0.05]
    S["rg_peak_mV"] = {n: float(L_["rg"][:, k].max()) for k, n in enumerate(("L RG ext", "R RG ext", "L RG flx", "R RG flx"))}
    S["mn_range_mV"] = {n: [float(L_["mn"][:, k].min()), float(L_["mn"][:, k].max())] for k, n in enumerate(names)}
    S["tension_range_N"] = {n: [float(L_["tension"][:, k].min()), float(L_["tension"][:, k].max())] for k, n in enumerate(names)}
    S["load_last_2s_over_weight"] = {n: float(L_["load"][late, k].sum() / W / max(late.sum(), 1)) for k, n in enumerate(("heel L", "toe L", "heel R", "toe R"))}
    S["rail_lateral_force_N"] = [float(np.abs(L_["rail"][late, 0]).mean()), float(np.abs(L_["rail"][:, 0]).max())] if A.stage == 5 else None
    S["foot_on_ground_time_fraction"] = {s: float(((L_["load"][:, 0 if s == "L" else 2] + L_["load"][:, 1 if s == "L" else 3]) > 0.05 * W).mean()) for s in ("L", "R")}
    S["steps"] = {}
    skip = int(round(2.0 / (DEC * DT)))                    # count after the first 2 s
    if len(Tt) < skip + 5:
        skip = 0
    for k, s in ((0, "L"), (2, "R")):
        on = (L_["load"][skip:, k] + L_["load"][skip:, k + 1]) > 0.10 * W
        on = np.concatenate(([False], on))               # a run that starts on the ground counts as one episode
        rises = np.flatnonzero(on[1:] & ~on[:-1]) + 1
        falls = np.flatnonzero(~on[1:] & on[:-1]) + 1
        n_cmp = min(len(rises), len(falls))
        dur = [(f - r) * DEC * DT for r, f in zip(rises[:n_cmp], falls[:n_cmp]) if f > r]
        S["steps"][s] = {"stance_episodes_after_2s": int(len(rises)),
                         "mean_interval_s": float(np.diff(rises).mean() * DEC * DT) if len(rises) > 2 else None,
                         "mean_stance_s": float(np.mean(dur)) if dur else None}
    # rhythm: bursts of each rhythm extensor half-center (rising through half its largest voltage, 0.4 s apart at least)
    late2 = np.arange(len(Tt)) >= skip
    S["rhythm"] = {}
    for k, n in enumerate(("L RG ext", "R RG ext")):
        x = L_["rg"][late2, k]
        on = x > 0.5 * x.max() if x.max() > 0.0 else np.zeros(len(x), bool)
        st = np.flatnonzero(on[1:] & ~on[:-1]) + 1
        keep = []
        for s_ in st:
            if not keep or (s_ - keep[-1]) * DEC * DT > 0.4:
                keep.append(s_)
        S["rhythm"][n] = {"bursts_after_2s": len(keep), "period_s": float(np.diff(keep).mean() * DEC * DT) if len(keep) > 2 else None}
    a_, b_ = L_["rg"][late2, 0] - L_["rg"][late2, 0].mean(), L_["rg"][late2, 1] - L_["rg"][late2, 1].mean()
    S["rhythm"]["extensor_L_R_correlation"] = float((a_ * b_).sum() / np.sqrt((a_ * a_).sum() * (b_ * b_).sum())) if (a_ * a_).sum() > 0 and (b_ * b_).sum() > 0 else None
    S["rhythm"]["hip_reading_deg"] = {s: [float(Q[late2, c].min()), float(Q[late2, c].max())] for s, c in (("L", 0), ("R", 4))}   # positive: flexion
    a_, b_ = Q[late2, 0] - Q[late2, 0].mean(), Q[late2, 4] - Q[late2, 4].mean()
    S["rhythm"]["hip_L_R_correlation"] = float((a_ * b_).sum() / np.sqrt((a_ * a_).sum() * (b_ * b_).sum())) if (a_ * a_).sum() > 0 and (b_ * b_).sum() > 0 else None
json.dump(S, open(os.path.join(OUT, "run_%d_summary.json" % A.stage), "w", encoding="utf-8"), indent=1)
P("Stage %d on Li's walker (w2l_li.xml), AnimatLab's muscle equation in the loop, bilateral RG circuit 96/204." % A.stage)
P("  map %s; tonic drive ext %.1f nA, flx %.1f nA; start pulses %s; contact %.1f nA per %.0f N; Ib %.1f nA per MaximumTension." % (
    A.map, A.te, A.tf, "on" if A.kick else "off", A.ctn_amp, A.cref, A.ibnA))
P("  harness: vertical %.0f percent of the weight%s; rail %s; start hold %.2f s." % (
    100 * A.support if A.stage not in (1, 5) else 0, "", "on (sideways only)" if (A.stage == 5 and FREE) else "off", A.hold))
P("  ran %.3f s of %.1f s.%s" % (S["duration_completed_s"], A.dur, "" if ended is None else " ENDED: %s at %.3f s." % (ended[1], ended[0])))
if A.stage == 1:
    P("  ground contacts logged: %d (must be 0); trunk pitch %.2f to %.2f deg." % (S["ground_contacts_logged"], float(L_["pitch"].min()), float(L_["pitch"].max())))
else:
    P("  trunk height %.4f m at the start, %.4f m at the end; travel %+.3f m." % (Z0, S["trunk_height_end_m"], S["trunk_travel_m"]))
    P("  time with a foot on the ground: left %.3f, right %.3f of the run; load in the last 2 s (share of the weight): %s." % (
        S["foot_on_ground_time_fraction"]["L"], S["foot_on_ground_time_fraction"]["R"], ", ".join("%s %.3f" % kv for kv in S["load_last_2s_over_weight"].items())))
    P("  stance episodes after 2 s: left %d, right %d." % (S["steps"]["L"]["stance_episodes_after_2s"], S["steps"]["R"]["stance_episodes_after_2s"]))
if S.get("rail_lateral_force_N"):
    P("  rail force: mean %.1f N, largest %.1f N." % tuple(S["rail_lateral_force_N"]))
P("  joint readings (deg, min to max): " + "; ".join("%s %+.1f to %+.1f" % (j, S["joint_readings_deg"][j]["min"], S["joint_readings_deg"][j]["max"]) for j in JOINTS))
P("  rhythm after 2 s: " + "; ".join("%s %d bursts, period %s" % (n, v["bursts_after_2s"], "none" if v["period_s"] is None else "%.3f s" % v["period_s"])
                                     for n, v in S["rhythm"].items() if isinstance(v, dict)) +
  "; extensor L/R correlation %s" % ("none" if S["rhythm"]["extensor_L_R_correlation"] is None else "%+.3f" % S["rhythm"]["extensor_L_R_correlation"]))
P("  hip readings after 2 s (deg, positive is flexion): left %+.1f to %+.1f, right %+.1f to %+.1f; L/R correlation %s." % (
    *S["rhythm"]["hip_reading_deg"]["L"], *S["rhythm"]["hip_reading_deg"]["R"],
    "none" if S["rhythm"]["hip_L_R_correlation"] is None else "%+.3f" % S["rhythm"]["hip_L_R_correlation"]))
P("  joints that reached a limit: %s" % (", ".join(S["joint_at_a_limit"]) or "none"))
P("  rhythm voltages, largest (mV): " + ", ".join("%s %.2f" % kv for kv in S["rg_peak_mV"].items()))
P("  tension, largest of each muscle (N): " + ", ".join("%s %.0f" % (n, S["tension_range_N"][n][1]) for n in names))
open(os.path.join(OUT, "run_%d_report.txt" % A.stage), "w", encoding="utf-8").write("\n".join(say) + "\n")
print("\nwrote", os.path.join(OUT, "run_%d_report.txt" % A.stage))
