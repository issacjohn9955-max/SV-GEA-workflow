"""Check imputation admission by genotype class, population and original missingness."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from audit import read_table
from experiment import sequence_change
from metrics import bins, metrics
from validation_gate import pass_cell


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("audit", "panel", "gate", "validation", "environment", "classification", "output"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    audit = json.loads((args.audit/"audit.json").read_text())
    panel = json.loads((args.panel/"manifest.json").read_text())
    gate = json.loads(args.gate.read_text())
    samples = pd.read_csv(args.environment,sep="\t").set_index("sample")
    category = pd.read_csv(args.classification,sep="\t").set_index("sample")
    for col in ("normalized_breed","population_category"):
        samples[col] = category[col].reindex(samples.index).fillna("unassigned")
    if len(samples) != panel["samples"]:
        raise ValueError("Population metadata not aligned")
    stages = np.zeros((len(samples),6),dtype=np.int64)
    chroms, data, variants = [],[],[]
    for chrom in audit["chromosomes"]:
        base = np.load(args.audit/f"{chrom}.npz")
        a1, a2 = base["a1"], base["a2"]
        observed = (a1 >= 0) & ((a2 >= 0) | (a2 == -3))
        diploid = observed & (a2 >= 0)
        old_het = diploid & (a1 != a2)
        new = np.load(args.panel/"predictions"/f"{chrom}.npz")
        v,s,g = (new[k] for k in ("selected_variant","selected_sample","selected_gt"))
        imputed_per_sample = np.bincount(s,minlength=len(samples))
        staged = np.stack((observed.sum(axis=0), (~observed).sum(axis=0),
                           imputed_per_sample, old_het.sum(axis=0), diploid.sum(axis=0),
                           np.bincount(s[g==1],minlength=len(samples))),axis=1)
        stages += staged
        chroms.append(dict(chrom=chrom, missing_before=staged[:,1].sum(),
                           n_imputed=len(g), loci_with_imputation=len(np.unique(v)),
                           missing_after=staged[:,1].sum()-len(g), targeted=len(new["target_variant"])))
        called = observed.sum(axis=1)
        f = (np.where(observed,a1,0).clip(0,1) + np.where(diploid,a2,0).clip(0,1)).sum(axis=1)
        an = called+diploid.sum(axis=1)
        alt = f / np.maximum(an,1)
        f_imputed = np.bincount(v,weights=g,minlength=len(alt))
        n_imputed = np.bincount(v,minlength=len(alt))
        af1 = (f+f_imputed)/np.maximum(an+2*n_imputed,1)
        variants.append(pd.DataFrame(dict(chrom=chrom,site_index=np.arange(len(called))+1,
                                          original_missing=1-called/len(samples),n_imputed=n_imputed,
                                          derived_missing=1-(called+n_imputed)/len(samples),
                                          alt_freq=np.where(n_imputed>0,alt,np.nan),
                                          new_alt_freq=np.where(n_imputed>0,af1,np.nan))))
        val = args.validation/f"chr{chrom}_struct_confirm"/"evaluation.npz"
        if not val.exists():
            continue
        holdout = np.load(val)
        block = gate["chromosomes"][chrom]
        pred = holdout["predicted"]
        supported = pass_cell(holdout["gp"],holdout["freq"],holdout["marker_missing"])
        supported &= block["pass"] & ~np.isin(pred,block["blocked_genotypes"])
        gp = holdout["gp"]
        rows = read_table(args.audit / f"{chrom}.tsv")
        kinds, lengths = zip(*(sequence_change(row["ref"], row["alt"]) for row in rows))
        idx = holdout["variant"]
        af = holdout["freq"]
        data.append(pd.DataFrame(dict(chrom=chrom,site=holdout["variant"],sample_idx=holdout["individual"],
                                      truth=holdout["truth"],call=pred,baseline=holdout["baseline"],
                                      accepted_gt=np.where(supported,pred,-1),
                                      ds=gp[:,1]+2*gp[:,2],accepted=supported,score=np.max(gp,axis=1),
                                      MAF=bins(np.minimum(af,1-af),[0,.01,.05,.10,.25,.501]),
                                      SV_class=np.asarray(kinds)[idx],
                                      span=bins(np.asarray(lengths)[idx],[50,100,500,1000,5000,100000,np.inf]),
                                      missingness=bins(holdout["marker_missing"],[0,.01,.03,.10,.25,1.001]))))

    frame = pd.concat(data,ignore_index=True)
    site_id = pd.factorize(pd.MultiIndex.from_frame(frame[["chrom","site"]]))[0]
    frame["site_id"] = site_id
    for group in ("population_category","normalized_breed","group"):
        frame[group] = samples[group].to_numpy()[frame["sample_idx"].to_numpy()]
    candidates = []
    for key in ("overall","chrom","population_category","normalized_breed","group","MAF","SV_class","span","missingness"):
        subsets = [("all",frame)] if key == "overall" else frame.groupby(key,sort=True)
        for label, batch in subsets:
            t = batch.truth.to_numpy()
            for name, dose in (("call","ds"),("baseline","baseline"),("accepted_gt","ds")):
                local_site = pd.factorize(batch.site_id)[0]
                if name == "call":
                    ds = batch.ds.to_numpy()
                    score = batch.score.to_numpy()
                    valid = np.isfinite(score)
                    brier = np.mean((score[valid]-(batch.call.to_numpy()[valid]==t[valid]))**2) if valid.any() else np.nan
                else:
                    ds = batch[dose].to_numpy()
                    brier = np.nan
                m = metrics(t,batch[name].to_numpy(),ds,local_site,int(local_site.max()+1))
                candidates.append(dict(dimension=key,stratum=label,method=name,calibration_brier=brier,**m))
    pd.DataFrame(candidates).to_csv(out/"accuracy_by_population.tsv",sep="\t",index=False)
    pd.DataFrame(chroms).to_csv(out/"chromosome_imputation.tsv",sep="\t",index=False)
    pd.concat(variants).to_csv(out/"variant_quality.tsv.gz",sep="\t",index=False,compression="gzip")
    sample_table = samples.join(pd.DataFrame(stages,index=samples.index,columns=[
        "n_original","n_missing","n_imputed","n_het_before","n_diploid_before","n_imputed_het"
    ]))
    sample_table["missing_before"] = sample_table.n_missing/panel["records"]
    sample_table["missing_after"] = (sample_table.n_missing-sample_table.n_imputed)/panel["records"]
    sample_table["heterozygosity_before"] = sample_table.n_het_before/sample_table.n_diploid_before
    sample_table["heterozygosity_after"] = (sample_table.n_het_before+sample_table.n_imputed_het)/(sample_table.n_diploid_before+sample_table.n_imputed)
    sample_table.to_csv(out/"sample_quality.tsv.gz",sep="\t",compression="gzip")
    env = ["bio3","bio15","bio18","wind","srad","lon","lat"]
    group_level = sample_table.groupby("group")[["missing_before","missing_after","n_imputed",*env]].mean()
    group_level.corr(method="spearman").loc[env,["missing_before","missing_after","n_imputed"]].to_csv(
        out/"group_environment_missingness.tsv",sep="\t")
    print("Panel quality verified",len(frame),len(sample_table),flush=True)


if __name__ == "__main__":
    main()
