"""Run one stage of the frozen exploratory PC5/K10 release."""
import argparse
import fcntl
import json
import os
from pathlib import Path
import sys

# Bound BLAS before importing numerical packages in every entry mode.
for variable in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[variable]="1"

from release_common import ROOT, engine, get_paths, lock_stage, validate_config, versions, work_receipt
import marginal


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=("preflight","prepare","gea","sensitivity","multivariate","evidence","prediction","figures"))
    p.add_argument("--data-root",type=Path,required=True)
    p.add_argument("--environment",type=Path,default=ROOT/"docs/multi_environment/data/environment")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mode",choices=("development","pilot","validation","production"),default="pilot")
    p.add_argument("--receipt",type=Path)
    p.add_argument("--authorize-production",action="store_true")
    p.add_argument("--dry-run",action="store_true")
    p.add_argument("--workers",type=int)
    p.add_argument("--memory-gib",type=int)
    p.add_argument("--chromosomes",nargs="+")
    p.add_argument("--environments",nargs="+")
    p.add_argument("--full-chromosome-benchmark",action="store_true")
    p.add_argument("--loci",type=Path,help="Explicit one-ALT-per-line list for candidate sensitivity")
    p.add_argument("--rscript",default=os.getenv("SV_RSCRIPT","Rscript"))
    p.add_argument("--stage-name",help="Named alternate stage output, e.g. a separate validation benchmark")
    p.add_argument("--gea-stage",default="gea",help="Source GEA stage for evidence")
    p.add_argument("--evidence-stage",default="evidence",help="Source evidence stage for figures")
    p.add_argument("--sensitivity-stage",help="Optional sensitivity stage for evidence integration")
    p.add_argument("--focus-locus",help="ALT ID for the Fig. 4 evidence profile")
    p.add_argument("--focus-environment",help="Focal environment for the Fig. 4 evidence profile")
    a=p.parse_args()
    for name in (a.stage_name,a.gea_stage,a.evidence_stage,a.sensitivity_stage):
        if name is not None and (not name or name in (".","..") or not all(c.isalnum() or c in "_-" for c in name)):
            p.error("Stage names must be single path components")
    if a.mode=="production" and a.stage in ("preflight","prepare","gea") and a.stage_name:
        p.error("Production core stages use the default directories")
    if a.workers is not None and a.workers<1:
        p.error("Need at least one worker")
    if a.memory_gib is not None and a.memory_gib<1:
        p.error("Memory limit must be positive")
    a.out=a.out.resolve()
    cfg=validate_config()
    paths,policy,env,defs,meta,audit,catalog,dose,group_pc=get_paths(a,cfg,
            require_approval=a.stage!="preflight" and not a.dry_run)
    identity,host,workers=work_receipt(a,cfg,paths,policy)
    software=versions(a.rscript)
    if a.stage=="preflight" or a.dry_run:
        print(json.dumps({"status":"preflight_ok","stage":a.stage,"requested_mode":a.mode,"work_spec":cfg["work_spec"],
            "environments":len(cfg["environments"]),"inputs_verified":len(paths),"available":host,"workers":workers,
            "host_sha256":engine.host_fingerprint(),"identity":identity,"software":software},indent=2))
        return
    out=a.out/(a.stage_name or a.stage)
    if out==a.out/"prepare" and a.stage!="prepare":
        p.error("Preparation directory is reserved")
    out.mkdir(parents=True,exist_ok=True)
    with (out/"stage.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        implementation={"multivariate":["multivariate_stage.py","rda.R"],"prediction":["prediction_stage.py"],
                        "evidence":["results_stage.py"],"figures":["figures_stage.py"]}.get(a.stage,[])
        stage_sha={name:engine.sha(Path(__file__).with_name(name)) for name in implementation}
        if stage_sha:
            stage_sha["software"]=software
        stage_identity={**identity,"stage":a.stage,"software":software}
        if stage_sha:
            stage_identity["implementation"]=stage_sha
        lock_stage(out,stage_identity)
        data=(cfg,paths,env,defs,meta,audit,catalog,dose,group_pc)
        if a.stage=="prepare":
            marginal.prepare(out,*data)
        elif a.stage in ("gea","sensitivity","multivariate"):
            prepared=marginal.load_preparation(a.out/"prepare",{**identity,"stage":"prepare","software":software},*data)
            avg,onehot,gram,grams,eligible=prepared
            marginal.configure_state(cfg,meta,env,group_pc,dose,audit,avg,onehot,gram,grams)
            if a.stage=="multivariate":
                from multivariate_stage import analyze
                analyze(cfg,a,out,env,eligible)
            else:
                marginal.marginal(out,cfg,a.mode,a.stage,a.chromosomes,a.environments,eligible,
                                  a.full_chromosome_benchmark,a.loci,workers)
        elif a.stage=="evidence":
            from results_stage import integrate
            integrate(a,cfg,out,defs,catalog,audit)
        elif a.stage=="prediction":
            from prediction_stage import predict
            predict(a,cfg,out,meta,env,dose,audit)
        else:
            from figures_stage import render_release
            render_release(a,cfg,out,defs,env)


if __name__=="__main__":
    try:
        main()
    except (ValueError,RuntimeError,FileNotFoundError) as exc:
        sys.exit(str(exc))
