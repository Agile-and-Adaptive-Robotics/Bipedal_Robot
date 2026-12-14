"""Measure one trial or many: acceptance, support, forward travel, step length, reach, joint ranges and trunk.

    D:\\Anaconda\\envs\\myo\\python.exe measure.py <folder> [prefix filter] [--save name]

Window 5 to 13 s unless a trial's own "window_s" says otherwise. A landing is the first step at which a foot's
vertical force rises through 37 N after at least 0.12 s unloaded. Angles: hip flexion positive, knee flexion negative.
"""
import json
import sys
from pathlib import Path

import mujoco
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
XML = r"D:\GitHub\Bipedal_Robot\Solid_Models\OpenSim\Gait2392_Robotbody\mjc\gait2392_simbody\gait2392_simbody_cvt3.xml"
model = mujoco.MjModel.from_xml_path(XML)
data = mujoco.MjData(model)
B = {n: model.body(n).id for n in ("pelvis", "toes_r", "toes_l", "calcn_r", "calcn_l")}
Q = {n: int(model.joint(n).qposadr[0]) for n in ("pelvis_tx", "pelvis_tz", "pelvis_tilt", "pelvis_list", "lumbar_extension", "lumbar_bending",
                                                 "hip_flexion_r", "hip_flexion_l", "knee_angle_r", "knee_angle_l", "ankle_angle_r", "ankle_angle_l")}
LO, HI = 5., 13.


def deg(x):
    return float(np.degrees(x))


def measure(prefix, window=None):
    lo, hi = window or (LO, HI)
    out = {"trial": prefix.name}
    r = json.loads(Path(str(prefix) + ".result.json").read_text(encoding="utf-8"))
    a, m = r.get("assessment", {}), r.get("measured", {})
    feet = (r.get("foot_clearance") or {}).get("feet", [])
    out.update(accepted=bool(a.get("accepted")), swings="/".join(str(f.get("sustained_swings")) for f in feet),
               period=a.get("period_s"), spring=m.get("mean_spring_support_bw"), explicit=m.get("explicit_support_bw"),
               foot=[x for x in (m.get("mean_foot_normal_bw") or [None, None])], wall=r.get("wall_s"),
               failed=",".join(k.replace("_gate", "")[:6] for k, v in a.items() if k.endswith("_gate") and v is False))
    try:
        asis = np.load(str(prefix) + ".assistance.npz", allow_pickle=False)
        if Path(str(prefix) + ".aligned.npz").exists():  # poses at every 2 ms after the warm-up
            al = np.load(str(prefix) + ".aligned.npz", allow_pickle=False)
            tm, QP = al["t"].astype(float), al["qpos"].astype(float)
        else:  # poses every 50 ms
            mech = np.load(str(prefix) + ".mechanics.npz", allow_pickle=False)
            tm, QP = mech["t"].astype(float), mech["qpos"].astype(float)
    except Exception as exc:  # noqa: BLE001
        out["error"] = repr(exc)[:120]
        return out
    cols, S = list(asis["columns"]), asis["samples"]
    t = S[:, cols.index("t")] if "t" in cols else np.arange(len(S)) * .002
    pel, toe = np.zeros((len(tm), 2)), {"r": np.zeros((len(tm), 2)), "l": np.zeros((len(tm), 2))}
    for i, qp in enumerate(QP):
        data.qpos[:] = qp
        mujoco.mj_kinematics(model, data)
        pel[i] = data.xpos[B["pelvis"]][:2]
        for s in "rl":
            toe[s][i] = data.xpos[B["toes_" + s]][:2]
    w = (tm >= lo) & (tm < hi)
    near = lambda i: int(np.argmin(abs(tm - t[i])))  # noqa: E731
    out["travel_m"] = float(pel[w][-1, 0] - pel[w][0, 0])
    out["speed_mps"] = out["travel_m"] / (tm[w][-1] - tm[w][0])
    out["pelvis_z_mm"] = 1000. * float(QP[w][-1, 2] - QP[w][0, 2]) if w.sum() > 1 else 0.
    out["pelvis_z_range_mm"] = 1000. * float(np.ptp(pel[w, 1]))
    out["sway_mm"] = 1000. * float(np.ptp(QP[w][:, Q["pelvis_tz"]]))
    out["tilt_deg"] = deg(float(QP[w][:, Q["pelvis_tilt"]].mean()))
    out["tilt_range_deg"] = deg(float(np.ptp(QP[w][:, Q["pelvis_tilt"]])))
    out["list_deg"] = deg(float(np.abs(QP[w][:, Q["pelvis_list"]]).mean()))
    out["lumbar_deg"] = deg(float(QP[w][:, Q["lumbar_extension"]].mean()))
    out["lean_deg"] = out["tilt_deg"] + out["lumbar_deg"]
    for s in "rl":
        for j in ("hip_flexion_", "knee_angle_", "ankle_angle_"):
            v = np.degrees(QP[w][:, Q[j + s]])
            out[f"{j}{s}_min"] = float(v.min())
            out[f"{j}{s}_max"] = float(v.max())
        name = ("right" if s == "r" else "left") + ("_vertical_GRF_N" if "right_vertical_GRF_N" in cols else "_GRFz_N")
        fz = S[:, cols.index(name)]
        on = fz > 37.
        land = [i for i in np.flatnonzero(on[1:] & ~on[:-1]) + 1 if lo <= t[i] < hi and not on[max(0, i - int(0.12 / 0.002)):i].any()]
        off = [i for i in np.flatnonzero(~on[1:] & on[:-1]) + 1 if lo <= t[i] < hi]
        out[f"land_{s}"] = len(land)
        if land:
            k = [near(i) for i in land]
            out[f"reach_{s}_mm"] = 1000. * float(np.mean([toe[s][i, 0] - pel[i, 0] for i in k]))
            out[f"hipland_{s}_deg"] = deg(float(np.mean([QP[i, Q["hip_flexion_" + s]] for i in k])))
            out[f"kneeland_{s}_deg"] = deg(float(np.mean([QP[i, Q["knee_angle_" + s]] for i in k])))
            out[f"steplen_{s}_mm"] = 1000. * float(np.mean(np.diff([toe[s][i, 0] for i in k]))) if len(k) > 1 else None
            out[f"stride_{s}_mm"] = 1000. * float(np.mean(np.diff([pel[i, 0] for i in k]))) if len(k) > 1 else None
            if len(k) > 1:
                duty = [np.mean(on[land[j]:land[j + 1]]) for j in range(len(land) - 1)]
                out[f"duty_{s}"] = float(np.mean(duty))
        if off:
            out[f"heeloff_{s}_mm"] = 1000. * float(np.mean([pel[near(i), 0] - toe[s][near(i), 0] for i in off]))
    return out


def mean(x):
    v = [x.get(k) for k in x if k.startswith(("hipland_", "kneeland_", "reach_", "steplen_", "stride_")) and x.get(k) is not None]
    return None


def line(o):
    f = lambda x, n=2: "-" if x is None else f"{x:.{n}f}"  # noqa: E731
    g = lambda p: np.mean([x for k, x in o.items() if k.startswith(p) and x is not None]) if any(o.get(k) is not None for k in o if k.startswith(p)) else None  # noqa: E731
    return (f"{o['trial'][:20]:20s} {'yes' if o.get('accepted') else 'no':>3s} sw {str(o.get('swings')):>5s} spr {f(o.get('spring'))} lift {f(o.get('explicit'))} | "
            f"travel {f(o.get('travel_m'))} speed {f(o.get('speed_mps'))} | step {f(g('steplen_'))} stride {f(g('stride_'))} reach {f(g('reach_'))} | "
            f"hip {f(g('hipland_'), 0)} knee {f(g('kneeland_'), 0)} | hipRoM {f(o.get('hip_flexion_r_max') - o.get('hip_flexion_r_min'), 0) if o.get('hip_flexion_r_max') is not None else '-'} "
            f"kneeRoM {f(o.get('knee_angle_r_max') - o.get('knee_angle_r_min'), 0) if o.get('knee_angle_r_max') is not None else '-'} | lean {f(o.get('lean_deg'), 1)} "
            f"sway {f(o.get('sway_mm'), 0)} failed: {o.get('failed') or 'none'}")


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    flt = sys.argv[2] if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else ""
    rows = []
    print(f"{'trial':20s} acc swings   spring  lift   | forward travel m, speed m/s | step, stride, reach in mm | hip and knee at landing deg | ranges deg | lean, sway | failed gates")
    for res in sorted(folder.glob(flt + "*/config.result.json")):
        try:
            o = measure(res.with_suffix("").with_suffix(""))
            if res.name == "config.result.json":
                o["trial"] = res.parent.name
        except Exception as exc:  # noqa: BLE001
            print(res.with_suffix("").with_suffix("").name, "ERROR", repr(exc)[:150]); continue
        rows.append(o); print(line(o))
    if "--save" in sys.argv:
        p = Path(sys.argv[sys.argv.index("--save") + 1])
        old = json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}
        for o in rows:
            old[o["trial"]] = o
        p.write_text(json.dumps(old, indent=0, sort_keys=True), encoding="utf-8")
    if rows:
        ok = [o for o in rows if o.get("accepted")]
        print(f"\n{len(rows)} trials, {len(ok)} accepted")
        for o in ok:
            print("  accepted:", line(o))
