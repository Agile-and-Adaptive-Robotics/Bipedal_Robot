"""Stage-5 supported gait experiment. Run one family per process; keep original recipes on disk."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
CASES = {"timing": (1., 1.), "gain075": (.75, 1.), "gain125": (1.25, 1.),
         "width080": (1., .8), "width120": (1., 1.2)}
REFINEMENTS = ("weaker", "stronger", "earlier", "later")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("family", choices=["w2lvar", "s3k", "syn6"])
parser.add_argument("--results", type=Path, default=HERE / "results")
parser.add_argument("--out", type=Path, default=HERE / "ground_tests")
parser.add_argument("--spinal", type=Path, default=Path("D:/GitHub/Bipedal_Robot/Code/MuJoCo_SNS/spinal"))
parser.add_argument("--case", choices=tuple(CASES)+REFINEMENTS)
parser.add_argument("--refine", action="store_true")
parser.add_argument("--repeat", action="store_true")
args = parser.parse_args()
fam = args.family
folder = args.out.resolve() / fam
folder.mkdir(parents=True, exist_ok=True)
def read(path):
    return json.loads(path.read_text(encoding="utf-8"))
def log(msg):
    with (folder / "CHECKPOINT.md").open("a", encoding="utf-8") as stream:
        stream.write("\n- " + msg + "\n")
def batch():
    import numpy as np
    def run(case, repeat=False):
        directory = folder / (case + ("_repeat" if repeat else ""))
        directory.mkdir(exist_ok=True)
        result = directory / "metrics.json"
        if not result.exists():
            cmd = [sys.executable, str(Path(__file__).resolve()), fam, "--case", case, "--out", str(args.out.resolve()),
                   "--results", str(args.results.resolve()), "--spinal", str(args.spinal.resolve())]
            if repeat:
                cmd.append("--repeat")
            with (directory / "run.log").open("w", encoding="utf-8") as stream:
                try:
                    subprocess.run(cmd, check=True, timeout=180, stdout=stream, stderr=subprocess.STDOUT)
                except (subprocess.SubprocessError, OSError) as exc:
                    log(f"{directory.name} failed: {exc}. See run.log.")
                    raise
            log(f"{directory.name}: saved metrics.json, recording.npz, and foot.npz.")
        return read(result)
    if args.refine:
        initial = read(folder/"selection.json")["best"]
        cases = {initial: run(initial), **{case: run(case) for case in REFINEMENTS}}
    else:
        cases = {case: run(case) for case in CASES}
    best = min(cases, key=lambda case: cases[case]["rank"])
    checks = {}
    for case in ([best] if args.refine else dict.fromkeys(("timing", best))):
        a = cases[case]
        b = run(case, True)
        same = a["rank"] == b["rank"]
        for name in ("recording.npz", "foot.npz"):
            with np.load(folder / case / name) as x, np.load(folder / (case+"_repeat") / name) as y:
                same &= x.files == y.files and all(np.array_equal(x[k], y[k]) for k in x.files)
        checks[case] = bool(same)
        log(f"{case}: all numerical and label arrays, and ranking criteria, exact in fresh process: {same}.")
    (folder / ("refined.json" if args.refine else "selection.json")).write_text(json.dumps({"best":best,"exact":checks},indent=2))
def trial():
    for key in list(os.environ):
        if key.startswith("AARL_"):
            del os.environ[key]
    for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
        os.environ[k]="1"
    results=args.results.resolve()
    dest=folder/(args.case+("_repeat" if args.repeat else ""))
    os.chdir(args.spinal)
    sys.path[:0]=[str(args.spinal),str(args.spinal/"w2l_cpg")]
    sys.argv=[sys.argv[0],fam,"0","1"]
    import prune_matrix as experiment
    import numpy as np
    import mujoco
    import kine_ref
    from sparse_pairwise_eval import SparsePairwiseForward
    runner=experiment.R
    assert mujoco.__version__=="2.3.7" and runner.DT==.002
    experiment.set_walk()
    os.environ["AARL_NPZ"]=str(dest/"recording.npz")
    os.environ["AARL_FOOT_FORCE_NPZ"]=str(dest/"foot.npz")
    fit=read(results/(read(results/"verified_solutions.json")[fam]["stem"]+".json"))
    fit.setdefault("drive_nA", fit["settings"]["drive"])
    build=runner.bn.build
    shift=0.
    if args.case in REFINEMENTS:
        gscale,width=CASES[read(folder/"selection.json")["best"]]
        if args.case=="weaker": gscale*=.90
        if args.case=="stronger": gscale*=1.10
        if args.case=="earlier": shift=-.5
        if args.case=="later": shift=.5
    else:
        gscale,width=CASES[args.case]
    meta={}
    def configured(*a,**kw):
        net=build(*a,**kw)
        c=net.compiled
        names=[p["name"] for p in net.net.populations]
        assert len(names)==fit["census"][0]
        rg=[i for i,n in enumerate(names) if n.startswith("RG_") and np.any(c.g_ion[:,i])]
        assert len(rg)==4 and np.isclose(c.tau_max_b[0,rg[0]],fit["base_tau_s"])
        c.tau_max_b[:,rg] *= fit["rg_tau_s"]/fit["base_tau_s"]
        for side in ("r","l"):
            j=names.index(fit["route"][1][:-1]+side)
            i=names.index("RG_F_"+side)
            c.g_max_non[j,i]*=fit["rg_pf_scale"]
            c.c_m[j]*=fit["pf_scale"]
            c.time_factor_membrane[j]=c.dt/c.c_m[j]
        pres=np.array([n.startswith("PF_") for n in names])
        posts=np.array([n.startswith("MN_") for n in names])
        ix=np.where(posts[:,None] & pres[None,:] & (c.g_max_non>0) & (c.del_e>0))
        assert len(ix[0])>0
        c.g_max_non[ix]*=gscale
        c.e_hi[ix]=c.e_lo[ix]+width*(c.e_hi[ix]-c.e_lo[ix])
        c.e_lo[ix]+=shift
        c.e_hi[ix]+=shift
        meta.update(shift_mV=shift,cells=len(names),positive_pf_mn_edges=len(ix[0]),gain=gscale,width=width)
        net.compiled=SparsePairwiseForward(c)
        return net
    runner.bn.build=configured
    metrics=runner.main(["--eval","--drive",str(fit["drive_nA"])])
    ref=kine_ref.ref_cached()
    with np.load(dest/"foot.npz") as foot,np.load(dest/"recording.npz") as rec:
        t=foot["t"]; during=(t>=2)&(t<13); loads=foot["upward_N"][during]
        complete=bool(t[-1]>=15.99 and np.all(np.diff(t)>0) and not metrics["nan"] and
                      all(np.isfinite(rec[k]).all() for k in ("neuro","q","com","ctrl")) and np.isfinite(loads).all())
        data={}
        intervals=[]
        for i,side in enumerate(("r","l")):
            events=kine_ref._loading_onsets(t[during],loads[:,i])
            dt=np.diff(events)
            keep=(dt>=.35)&(dt<=2.5)
            cycles=dt[keep]
            period=float(np.median(cycles)) if len(cycles) else None
            intervals.append(len(cycles))
            data[side]=dict(n=len(cycles),T=period,duty=float(np.mean(loads[:,i]>50)),target_T=ref["T_"+side],
                            target_duty=ref["duty_"+side],onsets=events.tolist())
        ds=float(np.mean(np.all(loads>50,axis=1)))
        errors=[abs(data[s]["T"]/data[s]["target_T"]-1) if data[s]["T"] else 1. for s in ("r","l")]
        dutyerror=sum(abs(data[s]["duty"]-data[s]["target_duty"]) for s in ("r","l"))
        # Require physical cycles on both sides before rewarding period, duty, and double support.
        rank=[int(not complete),sum(max(0,3-n) for n in intervals),max(errors),dutyerror+abs(ds-ref["ds"])]
    meta.update(complete=complete,rank=rank,legs=data,ds=ds,target_ds=ref["ds"],recipe_stage=5,
                drive=fit["drive_nA"],tau=fit["rg_tau_s"],pf_C=fit["pf_scale"],rg_pf=fit["rg_pf_scale"],
                model=str(runner.MODEL),model_sha256=hashlib.sha256(runner.MODEL.read_bytes()).hexdigest(),
                runner_kine_score=metrics["kine_score"],dt=runner.DT,elapsed=time.perf_counter()-START)
    (dest/"metrics.json").write_text(json.dumps(meta,indent=2,allow_nan=False))
if __name__=="__main__":
    START=time.perf_counter()
    if args.case: trial()
    else: batch()

