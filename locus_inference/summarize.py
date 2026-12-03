"""Publish eligibility and independent missingness benchmark summaries."""
import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

SPATIAL=Path(__file__).resolve().parents[1]/"spatial_inference"
sys.path.insert(0,str(SPATIAL))
# Load the sibling module explicitly. Both packages expose summarize.py.
from importlib.util import module_from_spec,spec_from_file_location
spec=spec_from_file_location("spatial_summary",SPATIAL/"summarize.py")
module=module_from_spec(spec)
spec.loader.exec_module(module)
bounds=module.bounds


def publish(root,out):
    out.mkdir(parents=True,exist_ok=True)
    e=pd.read_csv(root/"scan/eligibility.tsv.gz",sep="\t",dtype={"chrom":str})
    metrics=[]
    for method,status in [("LFMM2_CR2","individual_status"),("LFMM2_spatial_500","individual_spatial_status"),
                          ("group_spatial_GLS","group_gls_status")]:
        old=e.legacy_status.eq("included")
        new=e[status].eq("eligible")
        metrics.append(dict(method=method,total=len(e),old_tests=int(old.sum()),new_tests=int(new.sum()),
                            retained_from_previous=int((old&new).sum()),
                            added_incomplete=int((~old&new).sum()),
                            previously_eligible_now_gated=int((old&~new).sum()),
                            net_growth=int(new.sum()-old.sum()),
                            family_fraction=float(new.mean())))
        e.groupby(["legacy_status",status]).size().rename("ALT").to_csv(out/f"{method}_eligibility_reasons.tsv",sep="\t")
    pd.DataFrame(metrics).to_csv(out/"eligibility_comparison.tsv",sep="\t",index=False)
    for name, relative in [
        ("eligibility.tsv.gz","scan/eligibility.tsv.gz"),
        ("legacy_exclusions.tsv","inputs/legacy_exclusions.tsv"),
        ("missingness_group_correlation.tsv","inputs/missingness_group_correlation.tsv"),
        ("missingness_population.tsv","inputs/missingness_population.tsv"),
        ("availability_correlation.tsv","missingness/availability_correlation.tsv"),
        ("bounds_by_missing.tsv","bounds/bounds_by_missing.tsv"),
        ("method_equivalence.txt","method_equivalence.txt"),
    ]:
        (out/name).write_bytes((root/relative).read_bytes())
    rec={}
    phases=("missing_screen","missing_holdout","expanded","expanded_overlap")
    co=[]
    for phase in phases:
        directory=root/phase
        settings=json.loads((directory/"settings.json").read_text())
        for k in ("calls","legacy","pca_markers","out"):
            settings.pop(k,None)
        rec[phase]=settings
        if (directory/"denominators.json").exists():
            rec[phase]["denominators"]=json.loads((directory/"denominators.json").read_text())
        raw=directory/"results.tsv"
        frame=pd.read_csv(raw,sep="\t")
        frame["phase"]=phase
        co.append(frame)
        (out/f"{phase}_replicates.tsv.gz").write_bytes(gzip.compress(raw.read_bytes(),mtime=0))
    bias_dir=root/"effect_bias"
    bias_path=bias_dir/"results.tsv"
    if bias_path.exists():
        bias=pd.read_csv(bias_path,sep="\t").query('case=="mixed"')
        sums=["bias_testable_signal","directional_error_sum","abs_true_sum"]
        bias=bias.groupby(["mechanism","method","rep"])[sums].sum().reset_index()
        bias["directional_bias"]=bias.directional_error_sum/bias.bias_testable_signal
        bias["relative_bias"]=bias.directional_error_sum/bias.abs_true_sum
        values=[]
        for (mechanism,method),batch in bias.groupby(["mechanism","method"]):
            r={"mechanism":mechanism,"method":method,"n_replicates":len(batch)}
            for key in ("directional_bias","relative_bias"):
                m = batch[key].to_numpy()
                m = m[np.isfinite(m)]
                mean = np.mean(m)
                margin = module.t.ppf(.975,len(m)-1)*np.std(m,ddof=1)/np.sqrt(len(m))
                r.update({key:mean,key+"_lo":mean-margin,key+"_hi":mean+margin})
            values.append(r)
        pd.DataFrame(values).to_csv(out/"directional_effect_bias.tsv",sep="\t",index=False)
        (out/"effect_bias_replicates.tsv.gz").write_bytes(gzip.compress(bias_path.read_bytes(),mtime=0))
        rec["effect_bias"]=json.loads((bias_dir/"settings.json").read_text())
        for k in ("calls","legacy","pca_markers","out"):
            rec["effect_bias"].pop(k,None)
    rec["scan"]=json.loads((root/"scan/settings.json").read_text())
    rec["panel"]=json.loads((root/"inputs/complete.json").read_text())
    (out/"simulation_receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    raw=pd.concat(co,ignore_index=True)
    raw["fdp"]=raw.false_discoveries/raw.discoveries.clip(lower=1)
    raw["power"]=raw.true_discoveries/raw.n_signal.replace(0,np.nan)
    raw["coverage"]=raw.signal_covered/raw.signal_ci_n.replace(0,np.nan)
    raw["coverage_null"]=raw.null_covered/raw.null_ci_n.replace(0,np.nan)
    raw["rmse"]=np.sqrt(raw.squared_effect_error/raw.n_signal.replace(0,np.nan))
    raw["direction_accuracy"]=raw.sign_correct/raw.n_signal.replace(0,np.nan)
    for lev in range(5):
        raw[f"fpr_{lev}"]=raw[f"null_hits_{lev}"]/raw.n_null
    points=["fdp","power","coverage","coverage_null","rmse","direction_accuracy","mean_missing"]+[f"fpr_{i}" for i in range(5)]
    dims=["phase","mechanism","method","case"]
    for fname,keys in (("missing_validation",dims),("missing_validation_by_range",dims+["spatial_range_km"])):
        averaged=raw.groupby(keys+["rep"])[points].mean().reset_index()
        rows=[]
        for k,b in averaged.groupby(keys):
            row=dict(zip(keys,k))
            row["reps"]=len(b)
            for key in points:
                est,lower,upper=bounds(b[key])
                row.update({key:est,key+"_lo":lower,key+"_hi":upper})
            rows.append(row)
        pd.DataFrame(rows).to_csv(out/f"{fname}.tsv",sep="\t",index=False)
    strata=[]
    for key,b in raw.groupby(dims):
        for i,name in enumerate(("complete","0–2.5%","2.5–10%",">10%")):
            n=int(b[f"maf{i}_null"].sum())
            hit=int(b[f"maf{i}_hits"].sum())
            strata.append(dict(zip(dims,key),missingness=name,null_calls=n,nominal_rejections=hit,
                               nominal_null_p05=hit/n if n else np.nan))
    pd.DataFrame(strata).to_csv(out/"missingness_strata.tsv",sep="\t",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    publish(a.root,a.out)
