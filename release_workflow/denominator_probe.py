"""Recount finite PC5/K10 results across autosomes for BIO3 only."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import json
import multiprocessing
import os
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"

import numpy as np
import pandas as pd

from release_common import ROOT, engine, get_paths, validate_config, work_receipt
from marginal import configure_state, run_chromosome, valid_shard


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,required=True)
    p.add_argument("--environment",type=Path,default=ROOT/"docs/multi_environment/data/environment")
    p.add_argument("--preparation",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--workers",type=int,default=16)
    a=p.parse_args()
    a.mode="validation"
    a.memory_gib=None
    cfg=validate_config()
    paths,policy,env,defs,meta,audit,catalog,dose,pc=get_paths(a,cfg)
    identity,_,workers=work_receipt(a,cfg,paths,policy)
    prep_identity=json.loads((a.preparation/"identity.json").read_text())
    if any(prep_identity[key]!=identity[key] for key in ("config_sha256","inputs","source")):
        raise ValueError("Preparation underlying denominator probe differs")
    prep=json.loads((a.preparation/"complete.json").read_text())
    elig=a.preparation/"eligibility.tsv.gz"
    if engine.sha(elig)!=prep["sha256"]:
        raise ValueError("Eligibility checksum differs")
    cohort=pd.read_csv(elig,sep="\t",dtype={"chrom":str})
    avg,onehot=engine.group_aggregation(meta,env)
    keys={name:engine.sha(paths[name]) for name in ("markers","audit","dosage")}
    keys["solver"]=engine.sha(ROOT/"locus_inference/scan.py")
    gram,grams,_=engine.prepare_grams(dose,audit,None,a.preparation,keys)
    configure_state(cfg,meta,env,pc,dose,audit,avg,onehot,gram,grams)
    a.out.mkdir(parents=True,exist_ok=True)
    with (a.out/"probe.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        chromosomes=sorted(cohort[cohort.individual_catalog_eligible].chrom.unique(),key=int)
        spec=[tuple(cfg["work_spec"])]
        engine.atomic_json({"environments":["bio3"],"chromosomes":chromosomes,"jobs":len(chromosomes),
                            "scope":"single_environment_denominator_probe"},a.out/"tasks.json")
        jobs=[(c,np.flatnonzero(cohort.chrom.eq(c)&cohort.individual_catalog_eligible),["bio3"],spec,a.out)
              for c in chromosomes]
        with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context("fork")) as pool:
            tasks=[pool.submit(run_chromosome,j) for j in jobs]
            errors=[e for f in as_completed(tasks) for e in f.result()]
        if errors or not all(valid_shard(a.out,c,"bio3") for c in chromosomes):
            raise RuntimeError(f"{len(errors)} incomplete BIO3 shards")
        summaries=[]
        for c in chromosomes:
            data=pd.read_csv(a.out/c/"bio3.tsv.gz",sep="\t")
            count=data.groupby("method").locus.nunique().rename("finite_ALT").reset_index()
            count["chromosome"]=c
            summaries.append(count)
        across=pd.concat(summaries,ignore_index=True)
        engine.atomic_tsv(across,a.out/"by_chromosome.tsv")
        summary=across.groupby("method").finite_ALT.sum().rename("finite_ALT").reset_index()
        engine.atomic_tsv(summary,a.out/"total.tsv")
        engine.atomic_json({"scope":"BIO3 only; engineering test of estimability",
            "registered_alt":int(cohort.individual_catalog_eligible.sum()),"production":False,
            "config_sha256":identity["config_sha256"],"counts_sha256":engine.sha(a.out/"total.tsv")},
            a.out/"complete.json")
        print(summary.to_string(index=False),flush=True)


if __name__=="__main__":
    main()
