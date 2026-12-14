"""Publish only independently verified MATLAB results. Keep the historical figure inputs separate."""
import csv
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SOURCE = ROOT / "Sources" / "Table412"


def rows(file):
    with file.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def write(file, data):
    tmp = file.with_suffix(".new")
    with tmp.open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=data[0].keys(), lineterminator="\n")
        wr.writeheader()
        wr.writerows(data)
    tmp.replace(file)


def angle_grid(limits):
    return np.linspace(*np.fromstring(limits.strip("[]"), sep=" "), 5)


def main():
    configs = rows(SOURCE / "route_configurations.csv")
    points = rows(SOURCE / "route_points.csv")
    base = {c["site"]: c for c in configs if c["side"] == "baseline"}
    assert len(base) == 27 and len(configs) == 54
    summaries, data, published, anchors = [], [], [], []
    for c in configs:
        site, side = c["site"], c["side"]
        pp = [p for p in points if p["site"] == site and p["side"] == side]
        if side == "baseline" or c["diameter_saved_mm"] != "40":
            published.extend(pp)
            continue
        assert side == "optimized"
        back, knee = site == "ercspn_r", site == "vas_int_r"
        if back or knee:
            label = "trim"
        elif site in ("soleus_r", "med_gas_r"):
            label = "optimized"
        else:
            label = "routed"
        path = HERE / f"{site}_{label}_verified.json"
        v = json.loads(path.read_text())
        mat = path.with_suffix(".mat")
        count, gain, source_count = v["count"], v["G"], int(c["nBPA"])
        assert mat.exists() and v["replay_exact"] and count == 4*source_count and v["diameter_mm"] == 20
        assert v["site"] == site and v["violation"] == 0 and v["geom_arm_mm"] > v["ref_arm_mm"] + .1
        b = base[site]
        c.update(mat_file=str(mat), spec_source="Optimization20mm", diameter_nominal_mm=20, diameter_saved_mm=20,
                 nBPA=count, G_survey=gain, pulley_nPulleyBPA_c1=count, pulley_nPulleyBPA_c2=count,
                 tackleLineParts_c1=gain, tackleLineParts_c2=1, resting_length_m=v["L0"], tendon_length_m=v["tendon"],
                 kmax=v["kmax"], fitting_length_m=v["fitting"], pressure_kPa=v["pressure"],
                 Xi0_m=v["Xi0"], Xi1_N_per_m=v["Xi1"], Xi2_N_per_m=v["Xi2"], wraps=v["wraps"],
                 n_points=len(v["points_m"]), cross=" ".join(map(str, v["cross"])), bundle_offsets="[]", n_bundle_offsets=0,
                 eval_budget=v["first_evals"]+v["evals"], points_identical_to_baseline="false",
                 diameter_identical_to_baseline="true", pulley_identical_to_baseline="false",
                 rest_delta_m=v["L0"]-float(b["resting_length_m"]), tendon_delta_m=v["tendon"]-float(b["tendon_length_m"]),
                 spec_note=f"20 mm optimization. {v['mechanism']}. Coordinates in route_points.csv. Bundle mounts unverified.",
                 surveymeta_note=f"4 x 20 mm per former 40 mm unit. F620 per BPA {v['fmax_N']:.3f} N. See result and model in MAT.")
        if back:
            c.update(frames="pelvis>torso", kin_joint_names="lumbar_extension", kin_types="hinge",
                     theta1_range_deg="[-20 15]", theta2_range_deg="[0 0]", grading_slot=v["primary_crossing"],
                     primary_dof="lumbar_extension", secondary_dof="", domain_cells=len(v["angles_deg"]), excluded_cells=0,
                     master_name="", routingMode="parallel independent lines", spec_note="OpenSim stock Gait2392 pelvis and torso surface mounts. Four independent 20 mm lines. Check extension only.")
            pp = [pp[0], pp[-1]]
            for p, body, frame in zip(pp, v["frames"], (1, 3), strict=True):
                p.update(frame=body, frame_index=frame)
        if knee:
            pp[1].update(frame="femur", frame_index=1)
            pp[2].update(frame="femur", frame_index=1)
            c["spec_note"] += " Both knee guides on femur. The last row duplicates the tibial insertion in a rigid frame."
        assert len(pp) == c["n_points"]
        for i, (p, xyz, initial) in enumerate(zip(pp, v["points_m"], v["start_points_m"], strict=True), 1):
            p.update(point_index=i, x_m=xyz[0], y_m=xyz[1], z_m=xyz[2], point_class="optimized surface mount" if back else "optimized route point",
                     source=f"{mat}:result.points_m({i},:)")
            anchors.append(dict(site=site, point=i, frame=p["frame"], role=p["role"], start_x_m=initial[0], start_y_m=initial[1],
                                start_z_m=initial[2], x_m=xyz[0], y_m=xyz[1], z_m=xyz[2],
                                shift_mm=1000*np.linalg.norm(np.subtract(xyz, initial))))
        published.extend(pp)
        fields = ("domain", "active", "target_Nm", "torque_Nm", "start_geom_mm", "geometry_mm", "arm_mm", "force_N", "strain",
                  "fixed_angle_torque_Nm")
        vals = {f: np.array(v[f]).reshape((-1,1) if back else (5,5)) for f in fields}
        if knee:
            assert all(np.allclose(a,a[:,:1],equal_nan=True) for a in vals.values())
        qa = v["angles_deg"] if back else angle_grid(c["theta1_range_deg"])
        qb = [0] if back or knee else angle_grid(c["theta2_range_deg"])
        n, hits = 0, 0
        for i, alpha in enumerate(qa):
            for j, beta in enumerate(qb):
                row = {f:a[i,j] for f,a in vals.items()}
                if not row.pop("domain"):
                    continue
                assert row["active"] and row["force_N"]>0 and -1e-9 <= row["strain"] <= .240000001
                assert np.isclose(row["arm_mm"]*row["force_N"]*.001, row["torque_Nm"], atol=1e-8)
                margin = row["torque_Nm"]*np.sign(row["target_Nm"])-abs(row["target_Nm"])
                hits += int(margin>=-1e-6)
                n += 1
                data.append(dict(site=site, axis_1=c["kin_joint_names"].split(",")[0], angle_1_deg=alpha,
                                 axis_2="" if len(qb)==1 else c["kin_joint_names"].split(",")[1],
                                 angle_2_deg="" if len(qb)==1 else beta, **row, margin_Nm=margin, met=int(margin>=-1e-6)))
        mult = 5 if knee else 1
        assert hits*mult == v["hits"] and n*mult == v["loaded"]
        summaries.append(dict(site=site, muscle=c["muscle"].replace("Gastroocnemius","Gastrocnemius"), old_count_40mm=source_count, parallel_20mm=count,
                              travel_ratio=gain, rest_mm=1000*v["L0"], tendon_mm=1000*v["tendon"],
                              start_arm_mm=v["ref_arm_mm"], optimized_arm_mm=v["geom_arm_mm"], loaded_arm_mm=v["mean_arm_mm"],
                              max_point_shift_mm=v["max_shift_mm"], fixed_points_met=v["fixed_hits"]//mult, optimized_met=hits, poses=n,
                              active=n, torque_coverage_pct=100*v["coverage"], max_shortfall_Nm=v["worst_Nm"], F620_per_BPA_N=v["fmax_N"],
                              evaluations=c["eval_budget"], elapsed_worker_s=v["seconds"], fresh_replay="exact", result_file=str(mat)))
    assert len(summaries)==8
    opt=[c for c in configs if c["side"]=="optimized"]
    assert len(opt)==27 and sum(int(c["nBPA"]) for c in opt)==117
    assert all(int(c["diameter_saved_mm"])!=40 for c in opt)
    for c in configs:
        assert sum(p["site"]==c["site"] and p["side"]==c["side"] for p in published)==int(c["n_points"])
    write(HERE/"summary.csv",summaries)
    write(HERE/"sampled_torques.csv",data)
    write(HERE/"point_changes.csv",anchors)
    write(ROOT/"route_points.csv",published)
    write(ROOT/"route_configurations.csv",configs)
    text = (SOURCE/"table412_configurations.tex").read_text()
    text = "% Generated by Optimization20mm/publish20.py from verified local MATLAB results.\n"+text.split("\n",1)[1]
    start=text.index(r"\caption")
    end=text.index(r"\label")
    text=text[:start]+r"""\caption{Optimized configurations for 27 right-side actuator sites. A dagger marks the eight new routes. Each former 40~mm actuator contributes four parallel 20~mm actuators. $G$ is output travel divided by actuator travel. The two length differences use the archived baseline. The erector spinae now follows a different path from its baseline. Full sampled torque coverage is reported separately.}
"""+text[end:]
    lines=text.splitlines()
    for i, ln in enumerate(lines):
        if r"\dagger" not in ln:
            continue
        c=opt[int(ln.split("&")[0])-1]
        lines[i]=" & ".join(ln.split(" & ")[:2]+["20",str(c["nBPA"]),str(c["G_survey"]),f'{c["resting_length_m"]:.4f}',f'{c["tendon_length_m"]:.4f}',
                                      f'{1000*c["rest_delta_m"]:+.1f}',f'{1000*c["tendon_delta_m"]:+.1f}'])+r" \\"
    (ROOT/"table412_configurations.tex").write_text("\n".join(lines).replace(r"\footnotesize",r"\normalsize")+"\n",encoding="utf-8")
    details = [r"\small\noindent\textbf{Torque checks for the eight redesigned routes}\par\smallskip",
               r"\noindent The geometric moment arms are angle-weighted means. Positive values act in the target direction. Fixed and moved point tests use identical final actuator lengths, tendon lengths, and travel ratios. The knee has five distinct angles. All eight routes maintained tension and repeated exactly in a fresh MATLAB process.\par",
               r"\smallskip\centering\begin{tabular}{lrrrrr}\toprule",
               r"Muscle & Start (mm) & Optimized (mm) & Fixed points met & Moved points met & Min. margin (N\,m)\\\midrule"]
    for s in summaries:
        margin=min(r['margin_Nm'] for r in data if r['site']==s['site'])
        details.append(f"{s['muscle']} & {s['start_arm_mm']:.2f} & {s['optimized_arm_mm']:.2f} & {s['fixed_points_met']}/{s['poses']} & {s['optimized_met']}/{s['poses']} & {margin:+.3f}"+r"\\")
    details.extend([r"\bottomrule\end{tabular}\par\smallskip",
                    r"\raggedright\noindent The lumbar check covers extension only. Physical bundle packaging and clearance between routes remain unverified."])
    (ROOT/"optimized_checks.tex").write_text("\n".join(details)+"\n", encoding="utf-8")
    good=sum(r['optimized_met']==r['poses'] for r in summaries)
    report = [
        "# KompareXXVII | Eight 20 mm redesigns", "",
        f"All eight designs increased the mean moment arm in the target direction. {good} met or exceeded the human torque target at every sampled pose. All eight retained tension and repeated exactly in a fresh MATLAB process.",
        "", "The 16 former 40 mm actuators became 64 parallel 20 mm actuators. Including the 19 unchanged sites gives 117 actuators for the 27-site right-side inventory. The historical baseline has 51. The four-for-one rule sets the count. Each 20 mm unit uses its own length-dependent force at 620 kPa.", "",
        "| Muscle | Parallel 20 mm | Travel ratio | Rest / tendon (mm) | Mean geometric arm, start → optimized (mm) | Fixed points met | Optimized met | Worst deficit (N·m) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for s in summaries:
        report.append(f"| {s['muscle']} | {s['parallel_20mm']} | {s['travel_ratio']}:1 | {s['rest_mm']:.2f} / {s['tendon_mm']:.2f} | {s['start_arm_mm']:.2f} → {s['optimized_arm_mm']:.2f} | {s['fixed_points_met']}/{s['poses']} | {s['optimized_met']}/{s['poses']} | {s['max_shortfall_Nm']:.3f} |")
    report.extend(["","## Where torque falls short",""] if good<8 else ["","All sampled signed torques met their targets."])
    for row in data:
        if not row["met"]:
            report.append(f"- {row['site']} at {row['angle_1_deg']:.2f}° {row['axis_1']} produced {row['torque_Nm']:.3f} N·m against {row['target_Nm']:.3f} N·m.")
    report.extend(["", "## How to read the comparison", "",
        "The fixed-point control uses the final count, transmission, resting BPA length, and tendon length with the starting coordinates. This isolates the effect of moving points. The arm comparison uses rigid geometry before bracket deflection. At each sample the sign of the target torque sets the positive direction. A negative value means the line pulls the other way. The reported means use trapezoidal weights normalized over the allowed domain. Loaded arms and signed torque are reported separately. A pass requires tension and signed torque meeting the local target within 0.000001 N·m at every sampled pose.",
        "", "Erector spinae starts at the stock Gait2392 pelvis and torso attachments. The 2019 path has two upper turns and crosses the joint once. The initial 2:1 travel setting is a search guess. Direct, 2:1, and 3:1 transmissions were evaluated. The 31-angle lumbar extension test spans −20° to 15° and uses four independent lines with compliant mounts and the functional routing solver's local constraints. The old two-axis 2019 sweep has different geometry and loads.",
        "", "The seven other sites use their original torque grids and masks, with one shared tendon per parallel group in the survey model. The two hip sites each have 15 allowed samples. Vastus intermedius has five distinct knee angles with the other axis fixed. Its two guides follow the femur, as in bipedal_kinematics_bi_hip.m. The tibial insertion and its rigid copy stay together. Torque uses the line of tension crossing the joint. Distal guides on the same body cancel the internal cable forces between them. This changes five routes relative to the historical end-only calculation. The final checks use solved BPA contraction between 0 and 24%.",
        "", "The search varied the travel ratio, resting BPA length and tendon length, and point positions. It first tested 25 mm displacement per leg point, then up to 50 mm on deficient routes and 85 mm for the knee. The lumbar points used the OpenSim-based surface patches and standoff bounds. The objective rewarded signed target coverage and larger leverage, with penalties for slack, constraint violations, and torque deficits. Final knee and lumbar adjustments minimized the number of misses and worst deficit while requiring at least 0.1 mm of mean leverage improvement. A final small adjustment was retained only if it met every torque target without losing tension.",
        "", "**Scope.** These are computational sizing candidates. A passing sample grid does not establish continuous coverage, installable 4-, 8-, or 12-unit bundles, structural capacity, interference clearance among sites, or gait performance. No common CAD layout was solved. The MuJoCo sizing adapter retains its own body paths.",
        "", "## Files and reproduction", "",
        "- [Per-site values and verified MATLAB paths](summary.csv), [each sampled pose](sampled_torques.csv), and [every starting and optimized coordinate](point_changes.csv).",
        "- [Configuration inventory](../route_configurations.csv), [point inventory](../route_points.csv), [configuration PDF](../table412_configurations_review.pdf), and [historical inputs](../Sources/Table412). The inventory's fmax_N column belongs to the historical reference muscle. F620_per_BPA_N in summary.csv is the actuator force scale.",
        "- [Solver](fit20.m), [first pass](search20.m), and [progress](CHECKPOINT.md). Each phase saves a history and a best candidate. Only the verified MATLAB files listed in summary.csv supply the current tables. In the target histories a violation value of 1000 marks an early rejection before the full constraint check.",
        "- In this directory run the following stages with MATLAB R2025a. Completed searches are cached. Use a clean output directory containing the scripts and inputs.csv under KompareXXVII to reproduce from scratch. Replay must start in a separate process. Then run publish20.py and rebuild the standalone table in the parent directory.",
        "", "~~~powershell", *[f'matlab -batch "run20(\'{m}\')"' for m in ("search","refine","routing","target","polish","trim","replay")],
        r"& D:\Anaconda\envs\myo\python.exe publish20.py", "~~~", ""])
    (HERE/"SUMMARY.md").write_text("\n".join(report),encoding="utf-8")
    print(f"Published {len(configs)} configurations, {len(published)} points and {len(data)} distinct sampled poses.")


if __name__ == "__main__":
    main()
