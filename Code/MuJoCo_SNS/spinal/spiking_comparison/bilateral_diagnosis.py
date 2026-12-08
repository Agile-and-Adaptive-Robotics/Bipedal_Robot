"""Compare synchronous trajectories and contact-clock resets against the saved bilateral source."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

from run_trial import SPINAL, save_json


REFERENCE = SPINAL / "physics_fidelity/harness_sensitivity/pareto_reference"


def plot(root, candidate):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    with np.load(REFERENCE/"best_angle_at_three_pp_trajectory.npz") as g:
        t, q, force = (g[name] for name in ("t","q","upward_N"))
        joints = g["key_joints"].tolist()
    series = [("Graded", "#252525", "-", q, force)]
    for label, color, style, folder in (
        ("Spike count", "#BC641D", "--", root.parent/"ground_followup/bilateral/first"),
        ("Spike timing", "#00749C", ":", root/candidate/"first")
    ):
        with np.load(folder/"full.npz") as s, np.load(folder/"foot_ground.npz") as f:
            assert np.array_equal(s["t"], t)
            series.append((label,color,style,s["q"],f["upward_N"]))
    with plt.rc_context({"font.size":10, "font.family":"DejaVu Sans", "axes.spines.top":False,
                         "axes.spines.right":False, "svg.fonttype":"none"}):
        fig, axes = plt.subplots(2,2,figsize=(10,5.0),sharex=True,sharey="row",
                                 gridspec_kw={"height_ratios":[1,2]},layout="constrained")
        for i, side in enumerate(("r","l")):
            upper,lower = axes[:,i]
            upper.set_title(("Right leg","Left leg")[i],fontsize=12)
            for j,(label,color,style,angles,loads) in enumerate(series):
                above = (loads[:,i]>50) & (t>=2)
                switches = np.diff(np.r_[False,above,False].astype(int))
                starts,stops = np.flatnonzero(switches==1),np.flatnonzero(switches==-1)
                upper.broken_barh([(t[a],(b-a)*.002) for a,b in zip(starts,stops)],(2-j-.22,.44),
                                  facecolors=color)
                lower.plot(t,angles[:,joints.index("knee_angle_"+side)],style,c=color,lw=1.4,label=label)
            upper.set_yticks([0,1,2],["Spike timing","Spike count","Graded"])
            upper.set_ylim(-.5,2.5)
            upper.tick_params(axis="y",length=0)
            lower.grid(axis="y",color="#e1e1e1",lw=.5)
            lower.set(xlim=(2,16),xlabel="Time (s)",xticks=np.arange(2,17,2))
        axes[0,0].set_ylabel("Foot load >50 N")
        axes[1,0].set_ylabel("Knee angle (deg)")
        axes[1,1].legend(loc="lower right",fontsize=8,framealpha=.92,ncol=1)
        fig.savefig(root/"bilateral_loading.png",dpi=180)
        plt.close(fig)


def reset_test(root):
    from score import compare_repeat
    old = root.parent / "ground_followup/bilateral/first"
    control = root / "reset_control"
    checks = compare_repeat(control / "first", control / "repeat")
    assert checks and all(checks.values())
    with np.load(REFERENCE / "best_angle_at_three_pp_trajectory.npz") as g, np.load(
        old / "full.npz"
    ) as s, np.load(control / "first/full.npz") as ablated, np.load(
        root/"through/first/full.npz"
    ) as graded_output, np.load(root/"through/first/foot_ground.npz") as feet:
        t = g["t"]
        repeated_source = {k: np.array_equal(g[k],graded_output[k]) for k in g.files if k in graded_output}
        repeated_source.update({k:np.array_equal(g[k],feet[k]) for k in ("upward_N","normal_N","contact_count")})
        assert all(repeated_source.values())
        windows = {}
        for a,b in ((3.514,3.6),(3.6,3.88),(4.,5.),(5.,8.)):
            k = (t>=a)&(t<b)
            cols = [3,4,5,8,9,10]
            windows[f"{a}-{b}"] = {name:float(np.sqrt(np.mean((sig["q"][k][:,cols]-g["q"][k][:,cols])**2)))
                                   for name,sig in (("unaltered",s),("reset_suppressed",ablated))}
        k = t < 3.514
        identical_before = all(np.array_equal(s[key][k],ablated[key][k]) for key in ("q","ctrl","contact","neuro"))
        assert identical_before
    design = json.loads((control/"first/axon.json").read_text())
    save_json(root/"reset_test.json",dict(fresh_arrays=checks, same_before_reset=identical_before,
              suppressed_right_resets_s=design["suppressed_early_right_resets_s"],joint_RMSE_deg=windows,
              graded_output_control_exact=repeated_source))


def diagnose(folder):
    report = json.loads((folder / "result.json").read_text())
    design = json.loads((folder / "axon.json").read_text())
    sys.path.insert(0, str(SPINAL))
    import kine_ref
    with np.load(REFERENCE / "best_angle_at_three_pp_trajectory.npz") as g, np.load(
        folder / "full.npz"
    ) as s, np.load(folder / "foot_ground.npz") as loads:
        t = g["t"]
        assert np.array_equal(t, s["t"]) and np.array_equal(t, loads["t"])
        assert np.array_equal(g["key_joints"], s["key_joints"])
        names = g["key_joints"].tolist()
        ids = [names.index(f"{joint}_{side}") for side in "rl"
               for joint in ("hip_flexion", "knee_angle", "ankle_angle")]
        delta = (s["q"] - g["q"])[:, ids]
        selected = t >= 2.
        rmse = np.sqrt(np.mean(delta[selected]**2, axis=0))
        windows = {}
        for sec in range(16):
            k = (t >= sec) & (t < sec + 1)
            windows[sec] = dict(max_joint_difference_deg=float(np.max(np.abs(delta[k]))),
                                central_difference_rms_mV=float(np.sqrt(np.mean((s["neuro"][k, 2:10]-g["neuro"][k, 2:10])**2))),
                                load_difference_rms_N=np.sqrt(np.mean((loads["upward_N"][k]-g["upward_N"][k])**2,axis=0)).tolist())
        resets = {}
        thresholds = {}
        periods = {}
        for side, name in enumerate(("right", "left")):
            resets[name] = {}
            thresholds[name] = {}
            for mode, archive, force in (("graded",g,g["upward_N"]),("spiking",s,loads["upward_N"])):
                above = archive["contact"][:,side] > 20.
                resets[name][mode] = t[1:][above[1:] & ~above[:-1]].tolist()
                physical = force[:,side] > 50.
                thresholds[name][mode] = t[1:][physical[1:] & ~physical[:-1]].tolist()
                _, intervals, _, _, used, _, _ = kine_ref.sim_side(t,archive["q"],archive["neuro"],2.,
                                                                   "rl"[side],force)
                periods.setdefault(name,{})[mode] = float(np.mean(intervals)) if used and intervals else None
        source_stance = np.mean(g["upward_N"][selected]>50.,axis=0)
        stance = np.mean(loads["upward_N"][selected]>50.,axis=0)
        grade_com = g["com"][selected]
        copy_com = s["com"][selected]
        result = dict(cycles=report["cycles"], graded_stance=source_stance.tolist(),
                      spiking_stance=stance.tolist(),joint_rmse_deg=dict(zip([names[i] for i in ids],rmse.tolist())),
                      max_joint_rmse_deg=float(rmse.max()), windows=windows, clock_resets_s=resets,
                      mean_physical_periods_s=periods,
                      measured_50N_crossings_s=thresholds,
                      max_com_difference_m=np.max(np.abs(grade_com-copy_com),axis=0).tolist(),
                      physically_valid=bool(report["eligible"]))
        cycle_periods_match = all(v["spiking"] and abs(v["spiking"]/v["graded"]-1)<=.05 for v in periods.values())
        result["matched"] = bool(report["cycles"]==[10,10] and report["eligible"] and cycle_periods_match
                                 and np.max(np.abs(stance-source_stance))<=.02 and rmse.max()<=5.
                                 and not design.get("graded_output_control") and not design.get("suppressed_early_right_resets_s"))
    save_json(folder / "bilateral_diagnosis.json", result)
    print(folder.parent.name,report["cycles"],"stance",stance,"max joint RMSE",rmse.max(),"matched",result["matched"])
    return result


def summarize_sensitivity(root):
    cases = []
    for folder in sorted(root.glob("basin*")):
        diagnosis = json.loads((folder / "first/bilateral_diagnosis.json").read_text())
        design = json.loads((folder / "first/axon.json").read_text())["configuration"]
        rhythm = json.loads((folder / "rhythm/comparison.json").read_text())
        cases.append(dict(
            case=folder.name, axons_per_node=design["cells"], timestamp_us=design["timestamp_us"],
            cycles=diagnosis["cycles"], mean_period_s=diagnosis["mean_physical_periods_s"],
            stance=diagnosis["spiking_stance"], max_joint_rmse_deg=diagnosis["max_joint_rmse_deg"],
            ground_match=diagnosis["matched"], rhythm_periods_s=rhythm["periods_s"],
            rhythm_metrics_pass=all(rhythm["checks"].values()),
        ))
    save_json(root / "sensitivity.json", dict(
        cases=cases, ground_passes=sum(row["ground_match"] for row in cases),
        count_matches=sum(row["cycles"] == [10, 10] for row in cases),
        rhythm_metric_passes=sum(row["rhythm_metrics_pass"] for row in cases),
        fresh_repeats_per_corner=0,
    ))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reset-test", action="store_true")
    parser.add_argument("--plot-candidate")
    parser.add_argument("--summarize-sensitivity", action="store_true")
    args = parser.parse_args()
    if args.summarize_sensitivity:
        summarize_sensitivity(args.directory)
    elif args.plot_candidate:
        plot(args.directory,args.plot_candidate)
    elif args.reset_test:
        reset_test(args.directory)
    else:
        diagnose(args.directory)
