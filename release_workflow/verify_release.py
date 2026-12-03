"""Release regression tests using the validated 35-environment checkouts."""
import argparse
import json
import os
from pathlib import Path
import tempfile
from unittest.mock import patch

for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from release_common import ROOT, engine, get_paths, validate_config
from marginal import configure_state, run_chromosome, valid_shard


def read(path,**kw):
    return pd.read_csv(path,sep="\t",**kw)


def parse(path):
    return json.loads(path.read_text())


def verify_computation(args,cfg,paths,meta,env,audit,dose,pc,base):
    with np.load(base/"prepare/gram.npz") as cache:
        whole=cache["total"]
        minus=sum(cache[key] for key in cache.files if key not in ("5","total"))
        np.testing.assert_allclose(whole-cache["5"],minus,rtol=1e-10,atol=1e-8)
        sub={"5":cache["5"]}
    avg,onehot=engine.group_aggregation(meta,env)
    configure_state(cfg,meta,env,pc,dose,audit,avg,onehot,whole,sub)
    rows=read(base/"gea/family.tsv.gz",dtype={"chrom":str})
    found=rows[rows.chrom.eq("5")&rows.n_called.lt(1505)&rows.n_called.gt(1200)]
    row=int(audit.index[audit.locus.eq(found.locus.iloc[0])][0])
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        family=("5",np.array([row]),["bio3","bio15"],[(5,10)],root)
        result=engine.atomic_tsv
        def injected(data,file):
            if file.name=="bio15.tsv.gz":
                raise ValueError("test-only single-shard failure")
            return result(data,file)
        with patch.object(engine,"atomic_tsv",side_effect=injected):
            failure=run_chromosome(family)
        assert len(failure)==1 and valid_shard(root,"5","bio3") and not valid_shard(root,"5","bio15")
        before=(root/"5/bio3.tsv.json").read_bytes()
        assert not run_chromosome(family)
        assert (root/"5/bio3.tsv.json").read_bytes()==before
        direct=read(root/"5/bio3.tsv.gz")
        batched=read(base/"gea/5/bio3.tsv.gz")
        expected=batched[batched.locus_index.eq(row)].reset_index(drop=True)
        assert len(expected)>=4 and int(expected.n_individuals.min())<1505
        pd.testing.assert_frame_equal(direct,expected,check_exact=False,rtol=1e-9,atol=1e-11)


def verify_partitions(base,cfg,evidence):
    tasks=parse(base/"gea/tasks.json")
    assert tasks["specs"]==[[5,10]] and tasks["environments"]==cfg["environments"]
    assert tasks["registered_alt"]==320 and tasks["jobs"]==140
    for c in tasks["chromosomes"]:
        for e in ["bio3","bio15"]:
            a=read(base/"gea"/c/f"{e}.tsv.gz")
            b=read(base/"serial_smoke"/c/f"{e}.tsv.gz")
            pd.testing.assert_frame_equal(a,b,check_exact=False,rtol=1e-12,atol=1e-14)
    metadata=parse(evidence/"manifest.json")
    assert metadata["formal_statistical_acceptance"] is False
    assert metadata["cross_environment_total"]==320*35
    result=read(evidence/"associations.tsv.gz")
    assert len(result)>10_000
    for _,g in result.groupby("environment"):
        np.testing.assert_allclose(g.q_environment_BH,
            false_discovery_control(np.r_[g.p.to_numpy(),np.ones(320-len(g))])[:len(g)])
    np.testing.assert_allclose(result.q_all_BH,false_discovery_control(np.r_[result.p.to_numpy(),
            np.ones(320*35-len(result))])[:len(result)])
    assert result.inference_status.eq("exploratory_not_calibrated").all()
    omitted=read(evidence/"untested_pairs.tsv.gz")
    assert not omitted.duplicated(["locus","environment","method","pc","k"]).any()
    missing=omitted.query("method == 'group_spatial_GLS' and pc == 5 and k == 10")
    assert len(missing)+len(result)==320*35
    assert len(read(evidence/"alt_inventory.tsv.gz",dtype={"chrom":str}))==79173
    multi=parse(base/"multivariate/design_diagnostics.json")
    assert multi["conditional_design"]["rank"]==17 and multi["conditional_design"]["residual_df"]==67
    assert read(base/"multivariate/rda_axes.tsv").shape[0]==9
    assert parse(base/"prediction/complete.json")["held_out_spatial_blocks"]==34
    figures=parse(base/"figures/complete.json")
    assert all(any(name.startswith(f"fig{i}/paper/") for name in figures["files"]) for i in range(1,6))
    assert all(engine.sha(base/"figures"/k)==v for k,v in figures["files"].items())
    for meta in metadata["method_results"]:
        assert engine.sha(evidence/meta["path"])==meta["sha256"]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,required=True)
    p.add_argument("--environment",type=Path,default=ROOT/"docs/multi_environment/data/environment")
    p.add_argument("--results",type=Path,required=True)
    p.add_argument("--evidence-stage",default="evidence")
    a=p.parse_args()
    a.mode="validation"
    cfg=validate_config()
    paths,_,env,_,meta,audit,_,dose,pc=get_paths(a,cfg)
    verify_partitions(a.results,cfg,a.results/a.evidence_stage)
    verify_computation(a,cfg,paths,meta,env,audit,dose,pc,a.results)
    print("PASS: 35 ordered exposures, PC5/K10, complete ALT mapping, multi-worker equivalence, "
          "independent missing-mask fits, LOCO, fault isolation/resumption, FDR, conditional RDA, Fig. 1–5 and risk flags.")


if __name__=="__main__":
    main()
