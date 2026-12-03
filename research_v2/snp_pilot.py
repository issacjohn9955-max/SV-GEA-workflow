"""Matched, masked Chr1 SV prediction with local SNP dosage in five held-out folds."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

REGION="1:1-10000000"
ENCODING={"0/0":0,"0|0":0,"0/1":1,"1/0":1,"0|1":1,"1|0":1,"1/1":2,"1|1":2}


def neighbors(train, test, response):
    valid=np.isfinite(test[:,None,:])&np.isfinite(train[None,:,:])
    overlap=valid.sum(axis=2)
    delta=np.where(valid,test[:,None,:]-train[None,:,:],0)
    dist=np.divide((delta**2).sum(axis=2),overlap,out=np.full(overlap.shape,np.inf),where=overlap>=5)
    closest=np.argsort(dist,axis=1)[:,:12]
    distance=np.take_along_axis(dist,closest,axis=1)
    score=np.exp(-distance/.3)
    probs=score.sum(axis=1)
    estimate=score[:,:,None]*(response[closest,None]==np.arange(3))
    return np.divide(estimate.sum(axis=1),probs[:,None],out=np.full((len(test),3),np.nan),
                     where=probs[:,None]>0)


def calculate_stats(df):
    rows=[]
    for method,frame in df.groupby("method"):
        for threshold in (.0,.7,.8,.9,.95):
            used=frame[frame.score.ge(threshold)]
            a,b=used.truth.to_numpy(),used.call.to_numpy()
            tp=np.count_nonzero((a>0)&(b>0))
            nrc=np.count_nonzero((a==b)&((a>0)|(b>0)))/max(1,np.count_nonzero((a>0)|(b>0)))
            corr=np.corrcoef(a,used.dose)[0,1]**2 if len(a)>1 and np.std(a)>0 and np.std(used.dose)>0 else float("nan")
            rows.append(dict(method=method,threshold=threshold,masked=len(frame),accepted=len(a),
                             coverage=len(a)/len(frame),concordance=np.mean(a==b),nonref_concordance=nrc,
                             dosage_r2=corr,precision=tp/max(1,(b>0).sum()),recall=tp/max(1,(a>0).sum()),
                             f1=2*tp/max(1,(b>0).sum()+(a>0).sum()),
                             frequency_bias=np.mean(used.dose-a)/2))
    return pd.DataFrame(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("snp","aliases","calls","design","raw-audit","output"):
        p.add_argument(f"--{name}",required=True,type=Path)
    p.add_argument("--bcftools",default="bcftools")
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    def bcftools(*args):
        return subprocess.check_output([a.bcftools,*map(str,args)],text=True)
    sample=bcftools("query","-l",a.snp).splitlines()
    aliases=pd.read_csv(a.aliases,sep="\t",dtype=str)
    design=pd.read_csv(a.design/"individual_design.tsv",sep="\t",dtype={"id":str})
    audit=pd.read_csv(a.calls/"allele_audit.tsv.gz",sep="\t",dtype={"chrom":str})
    order=pd.read_csv(a.calls/"missingness_by_sample.tsv",sep="\t",dtype=str)
    if not np.array_equal(design.id,order["sample"]):
        raise ValueError("Sample order mismatch")
    aliases=aliases.melt(id_vars="sample",value_vars=["id","vcf_sample_id"],value_name="source").dropna()
    by_id=aliases.groupby("source")["sample"].agg(lambda x: sorted(set(x)))
    if any(len(by_id[x])!=1 for x in sample if x in by_id):
        raise ValueError("Ambiguous SNP aliases")
    matched={i:by_id[value][0] for i,value in enumerate(sample) if value in by_id}
    if len(set(matched.values()))!=len(matched):
        raise ValueError("Duplicate SNP aliases for a panel sample")
    position=design.reset_index().set_index("id")["index"]
    selected=position.loc[list(matched.values())].to_numpy()
    snp_pos=[]
    snp=[]
    for line in bcftools("query","-r",REGION,"-i",'N_ALT=1 && TYPE="snp"',"-f","%POS[\\t%GT]\\n",a.snp).splitlines():
        pos,*calls=line.split("\t")
        gt=np.array([ENCODING.get(calls[i],np.nan) for i in matched])
        freq=np.nanmean(gt)/2
        if np.isfinite(gt).mean()>=.90 and .02<=freq<=.98:
            snp_pos.append(int(pos))
            snp.append(gt)
    snp=np.asarray(snp).T
    sv_idx=np.flatnonzero((audit.chrom.eq("1")&audit.position.le(10_000_000)&audit.record_alleles.eq(1)&audit.literal
                           &audit.mac.ge(25)&audit.haploid_calls.eq(0)).to_numpy())
    raw_sites=pd.read_csv(a.raw_audit/"1.tsv",sep="\t",keep_default_na=False)
    if raw_sites[["pos","ref","alt"]].duplicated().any():
        raise ValueError("Duplicate source coordinates and alleles")
    # Map every ALT in source order, then take only selected original diploid calls.
    chrom_rows=np.flatnonzero(audit.chrom.eq("1").to_numpy())
    record_index=np.repeat(np.arange(len(raw_sites)),raw_sites.alt.str.split(",").str.len().where(raw_sites.alt.ne("."),0))
    if len(record_index)!=len(chrom_rows) or not np.array_equal(raw_sites.pos.to_numpy()[record_index],
                                                              audit.position.to_numpy()[chrom_rows]):
        raise ValueError("Original record and ALT order do not match")
    source_rows=record_index[np.searchsorted(chrom_rows,sv_idx)]
    with np.load(a.raw_audit/"1.npz") as raw:
        first=raw["a1"][np.ix_(source_rows,selected)].T
        second=raw["a2"][np.ix_(source_rows,selected)].T
    dose=np.where((first>=0)&(second>=0),(first==1).astype(float)+(second==1),np.nan)
    sv_pos=audit.position.to_numpy()[sv_idx]
    rng=np.random.default_rng(638173)
    candidates=np.flatnonzero((np.isfinite(dose).mean(axis=0)>.80)&(np.nansum(dose>0,axis=0)>=20))
    candidates=rng.choice(candidates,min(140,len(candidates)),replace=False)
    fold=np.empty(len(selected),int)
    fold[rng.permutation(len(selected))]=np.arange(len(selected))%5
    # Exclude accepted imputation cells from the masked validation truth.
    # The prediction stage uses the original observed calls below.
    rows=[]
    snp_pos=np.asarray(snp_pos)
    for j in candidates:
        near_sv=np.argsort(abs(sv_pos-sv_pos[j]))
        near_sv=near_sv[(sv_pos[near_sv]!=sv_pos[j])&(abs(sv_pos[near_sv]-sv_pos[j])<=1_000_000)][:48]
        near_snp=np.argsort(abs(snp_pos-sv_pos[j]))
        near_snp=near_snp[abs(snp_pos[near_snp]-sv_pos[j])<=1_000_000][:48]
        if min(len(near_sv),len(near_snp))<8:
            continue
        valid=np.isfinite(dose[:,j])
        for f in range(5):
            train=valid&(fold!=f)
            test=valid&(fold==f)
            if train.sum()<20 or test.sum()==0:
                continue
            for method,matrix in (("SV",dose[:,near_sv]),("SNP",snp[:,near_snp]),
                                  ("SNP_plus_SV",np.column_stack((snp[:,near_snp],dose[:,near_sv])))):
                prob=neighbors(matrix[train],matrix[test],dose[train,j])
                safe=np.isfinite(prob).all(axis=1)
                best=np.nan_to_num(prob,nan=-1).argmax(axis=1)
                rows.extend(dict(method=method,truth=y,call=c,score=score,dose=d) for y,c,score,d in
                            zip(dose[test,j],best,np.where(safe,np.max(prob,axis=1),np.nan),prob@np.arange(3),strict=True))
    result=calculate_stats(pd.DataFrame(rows))
    result.to_csv(a.output/"snp_pilot.tsv",sep="\t",index=False)
    (a.output/"snp_scope.json").write_text(json.dumps(dict(region=REGION,matched_samples=len(selected),
        snp_after_qc=len(snp_pos),sv_candidate_count=len(candidates),folds=5,seed=638173,
        target="original_observed_GT",production=False),indent=2)+"\n")


if __name__=="__main__":
    main()
