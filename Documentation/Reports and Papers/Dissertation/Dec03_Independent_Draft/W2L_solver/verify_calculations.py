"""Verify RC algebra and facts from four published scenarios, then re-evaluate the fitted pathways."""
from pathlib import Path
import argparse,copy,json
import numpy as np
import sympy as sy
from solve_networks import read,local_solution
def verify(root,out):
    s=sy.symbols("s");G=sy.Matrix([[s+2,-1],[-1,s+2]])
    H=sy.cancel((G.inv()*sy.Matrix([1,0]))[1])
    assert sy.cancel(H-1/((s+1)*(s+3)))==0
    assert (-sy.diff(H,s)/H).subs(s,0)==sy.Rational(4,3)
    assert -sy.diff(1/(s*s+3*s+1),s).subs(s,0)==3
    report={}
    for fam,ctrl,stemkey in [("w2lvar","w2lvar_joint_phase.json",None),("s3k","s3k_phase_final.json","selected"),("syn6","syn6_phase_gain.json","selected")]:
        r=read(out/ctrl);row=r[stemkey] if stemkey else r
        stem=row["stem"];d=read(out/(stem+".json"));base=read(out/(fam+"_nominal.json"))["local"]
        cc=copy.deepcopy(base["cells"]);ed=copy.deepcopy(base["source_edges"])
        cc[0]["C"]*=d["pf_scale"];ed[0][0]*=d["rg_pf_scale"]
        solved=local_solution(cc,ed)
        with np.load(out/(stem+".npz")) as a,np.load(out/(stem+"_repeat.npz")) as b:
            assert a.files==b.files and all(np.array_equal(a[k],b[k]) for k in a.files)
        h=d["timing"]["lock"];T=d["timing"]["rg"]["period_s"];assert abs(T/2.4668-1)<=.01 and abs(h["phase"]-.10)<=.005 and h["paired"]==h["cycles"]==8
        hist=read(out/(fam+"_nominal.json"))["historical"]
        S=root/"Code/MuJoCo_SNS/spinal"; records=[json.loads(line) for line in (S/f"prune_results_{fam}.jsonl").read_text().splitlines()]
        archived=next(r for r in records if r["config"]=="full" and r["mode"]=="WALK")["metrics"]["kine_components"];assert hist==archived
        report[fam]={"stem":stem,"T":T,"relative_error_percent":100*(T/2.4668-1),"phase":h["phase"],"exact_repeat":True,"local_fitted":solved}
    l=read(out/"W2L_nominal.json")["local"]; assert l["Hurwitz"] and l["first_moment_s"]<0
    fb=read(out/"W2L_feedback.json"); assert fb["spectral_radius"]<1 and abs(fb["closed_dc"]-fb["discrete_dc"])<2e-6
    R=root/"Code/MuJoCo_SNS/spinal/virtual_walker_20261031/runs"
    best=read(R/"rustuna108_ground_home_v1"/"BEST.json")["trial"];d=best["diagnostics"]
    objective=d["upward_assistance_BW"]+.02*d["foot_force_p95_BW"]+.002*d["foot_force_peak_BW"]+.05*max(0,(.03-d["relative_belt_speed_m_s"])/.03)
    np.testing.assert_allclose(best["value"],objective,rtol=1e-12);assert read(R/"RUSTUNA108_WINNER_VERIFICATION.json")["all_numeric_arrays_byte_exact"]
    (out/"verified_solutions.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    for fam,d in report.items():
        l=d["local_fitted"];print(fam,d["relative_error_percent"],l["numerator"][-1],l["poles"],l["dc_gain"],l["first_moment_s"])
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--repo",type=Path,default=Path("D:/GitHub/Bipedal_Robot"));p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent/"results")
    a=p.parse_args();verify(a.repo,a.out)

