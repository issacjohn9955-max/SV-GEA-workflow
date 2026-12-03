"""Build and reconcile candidate ALT doses from audited frozen GT and accepted edits."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ("audit","panel","legacy","classification","out"):
        p.add_argument(f"--{flag}",type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    if (a.out/"complete.json").exists():
        return
    inputs=json.loads((a.audit/"audit.json").read_text())
    panel=json.loads((a.panel/"manifest.json").read_text())
    old=pd.read_csv(a.legacy/"marker_catalog.tsv.gz",sep="\t")
    meta=pd.read_csv(a.legacy/"individual_design.tsv",sep="\t")
    category=pd.read_csv(a.classification,sep="\t").set_index("sample")
    legacy=np.load(a.legacy/"dosage_complete.npy",mmap_mode="r")
    if len(meta)!=panel["samples"]:
        raise ValueError("Panel and design sample counts differ")
    ids=meta.iloc[:,0]
    if not set(ids)<=set(category.index):
        raise ValueError("Population table misses frozen individuals")
    dosage=np.lib.format.open_memmap(a.out/"dosage.npy",mode="w+",dtype=np.float32,shape=(len(old),len(meta)))
    copies=np.lib.format.open_memmap(a.out/"allele_count.npy",mode="w+",dtype=np.int8,shape=dosage.shape)
    ploidy=np.lib.format.open_memmap(a.out/"ploidy.npy",mode="w+",dtype=np.uint8,shape=dosage.shape)
    rows=[]
    counts=np.zeros((len(meta),8),dtype=np.int64)
    outj,site_offset=0,0
    for chrom in inputs["chromosomes"]:
        sites=pd.read_csv(a.audit/f"{chrom}.tsv",sep="\t",dtype=str,keep_default_na=False)
        raw=np.load(a.audit/f"{chrom}.npz")
        pred=np.load(a.panel/f"predictions/{chrom}.npz")
        u,v=raw["a1"],raw["a2"]
        miss=(u<0)|((v<0)&(v!=-3))
        depth,quality=raw["dp"],raw["gq"]
        counts[:,0]+=miss.sum(axis=0)
        counts[:,1]+=(~miss).sum(axis=0)
        counts[:,2]+=((quality>=20)&(~miss)).sum(axis=0)
        counts[:,3]+=((depth>=5)&(~miss)).sum(axis=0)
        counts[:,4]+=((quality>=0)&miss).sum(axis=0)
        counts[:,5]+=((depth>=0)&miss).sum(axis=0)
        counts[:,6]+=((quality>=20)&miss).sum(axis=0)
        counts[:,7]+=((depth>=5)&miss).sum(axis=0)
        s,j,g=[pred[k] for k in ("selected_variant","selected_sample","selected_gt")]
        event_counts=np.bincount(s,minlength=len(sites))
        if not np.all(miss[s,j] & np.isin(g,(0,1,2))):
            raise ValueError("Imputation did not target unresolved GT")
        u[s,j],v[s,j]=np.minimum(g,1),np.maximum(g-1,0)
        observed=(u>=0)&((v>=0)|(v==-3))
        n=np.where(observed,1+(v>=0),0).astype(np.uint8)
        for i,entry in enumerate(sites.itertuples(index=False)):
            if entry.alt==".":
                continue
            alts=entry.alt.split(",")
            for k,alt in enumerate(alts,1):
                locus=f"SV{site_offset+i+1:09d}_A{k}"
                legacy_row=old.iloc[outj]
                if (locus,chrom,int(entry.pos),alt)!=(legacy_row.locus,str(legacy_row.chrom),legacy_row.position,legacy_row.alt):
                    raise ValueError(f"ALT catalog mapping differs: {locus}")
                x1,x2=u[i],v[i]
                called=n[i]>0
                c=(x1==k).astype(np.int8)+(x2==k)
                d=2*np.divide(c,n[i],out=np.full(len(meta),np.nan,dtype=np.float32),where=called)
                copies[outj]=np.where(called,c,-1)
                dosage[outj]=d
                ploidy[outj]=n[i]
                pcount=int(n[i,called].sum())
                mac=min(int(c[called].sum()),pcount-int(c[called].sum()))
                variant=np.ptp(d[called])>0 if called.any() else False
                reason=("included" if legacy_row.lfmm_eligible else "no_call" if not called.any()
                        else "incomplete_invariant" if not called.all() and not variant
                        else "incomplete_variable" if not called.all() else "complete_invariant")
                literal=not (set((entry.ref+alt).upper())-set("ACGTN"))
                rows.append(dict(locus=locus,chrom=chrom,position=int(entry.pos),alt_index=k,legacy_status=reason,
                                 original_missing=int(miss[i].sum()),imputed=int(event_counts[i]),
                                 n_called=int(called.sum()),allele_denominator=pcount,mac=mac,
                                 variable=variant,record_alleles=len(alts),literal=literal,
                                 haploid_calls=int((n[i]==1).sum()),diploid_calls=int((n[i]==2).sum())))
                outj+=1
        site_offset+=len(sites)
        print(f"audited {chrom}: {outj} cumulative ALT",flush=True)
    assert len(old)==outj and site_offset==panel["records"]
    keep=old.lfmm_eligible.to_numpy()
    np.testing.assert_array_equal(np.asarray(dosage[keep]).T,legacy)
    report=pd.DataFrame(rows)
    for field in ("original_missing","imputed"):
        report[f"{field}_fraction"]=report[field]/len(meta)
    legacy_flags=report.assign(multi=report.record_alleles.gt(1),nonliteral=~report.literal,
                               haploid=report.haploid_calls.gt(0),sex=report.chrom.isin(["Z","W"]))
    aggregate=legacy_flags.groupby("legacy_status").agg(
        alts=("locus","size"),multiallelic=("multi","sum"),nonliteral=("nonliteral","sum"),
        with_haploid_calls=("haploid","sum"),sex_chromosome=("sex","sum"))
    aggregate.to_csv(a.out/"legacy_exclusions.tsv",sep="\t")
    report.to_csv(a.out/"allele_audit.tsv.gz",sep="\t",index=False,compression="gzip")
    qc=meta[["group","lon","lat","bio3","bio15","bio18","wind","srad", "PC1","PC2","PC3","PC4","PC5"]].copy()
    qc["sample"]=ids
    qc["population_category"]=category.loc[ids,"population_category"].to_numpy()
    qc["missing_rate"]=counts[:,0]/site_offset
    qc["observed_GQ20"]=counts[:,2]/np.maximum(counts[:,1],1)
    qc["observed_DP5"]=counts[:,3]/np.maximum(counts[:,1],1)
    qc["missing_GQ_availability"]=counts[:,4]/np.maximum(counts[:,0],1)
    qc["missing_DP_availability"]=counts[:,5]/np.maximum(counts[:,0],1)
    qc.to_csv(a.out/"missingness_by_sample.tsv",sep="\t",index=False)
    group=qc.groupby("group").mean(numeric_only=True)
    dependent=["missing_rate","observed_GQ20","observed_DP5","missing_GQ_availability","missing_DP_availability"]
    group.corr(method="spearman").loc[["bio3","bio15","bio18","wind","srad","lon","lat","PC1","PC2","PC3","PC4","PC5"],
                                     dependent].to_csv(a.out/"missingness_group_correlation.tsv",sep="\t")
    qc.groupby("population_category").missing_rate.agg(["size","median","mean","max"]).to_csv(
        a.out/"missingness_population.tsv",sep="\t")
    dosage.flush()
    copies.flush()
    ploidy.flush()
    complete=dict(panel_sha256=panel["files"]["genotypes.gt.bcf"]["sha256"],n_alts=len(report),
                  n_individuals=len(meta),n_groups=meta.group.nunique(),records=site_offset,
                  legacy_complete_verified=int(keep.sum()),source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    temp=a.out/"complete.partial"
    temp.write_text(json.dumps(complete,indent=2)+"\n")
    temp.replace(a.out/"complete.json")


if __name__=="__main__":
    main()
