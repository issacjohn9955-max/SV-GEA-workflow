"""Summarize raw call evidence without exporting individual identifiers."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", type=Path, required=True)
    parser.add_argument("--calls", type=Path, required=True)
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--raw-vcf", type=Path, required=True)
    parser.add_argument("--snp", type=Path, action="append", default=[])
    parser.add_argument("--aliases", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bcftools", default="bcftools")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    individual = pd.read_csv(args.design/"individual_design.tsv", sep="\t")
    entries=[]
    masks=[]
    for path in sorted(args.audit.glob("*.npz")):
        with np.load(path) as arrays:
            a1,a2,dp,gq=(arrays[key] for key in ("a1","a2","dp","gq"))
        if a1.shape[1] != len(individual):
            raise ValueError("Unexpected cohort dimensions")
        called=(a1>=0)&(a2>=0)
        partial=((a1>=0)^(a2>=0))&(a2!=-3)
        other=a2==-3
        state=np.select([called,partial,other],["diploid_called","diploid_partial","other_encoding"],
                        default="missing_both")
        for status in ("diploid_called","diploid_partial","missing_both","other_encoding"):
            idx=state==status
            entries.append(dict(chrom=path.stem,status=status,cells=int(idx.sum()),
                                dp_present=int((idx&(dp>=0)).sum()),positive_dp=int((idx&(dp>0)).sum()),
                                dp_at_least_5=int((idx&(dp>=5)).sum()),
                                gq_present=int((idx&(gq>=0)).sum()),
                                gq_at_least_20=int((idx&(gq>=20)).sum()),
                                heterozygous_diploid=int((idx&called&(a1!=a2)).sum())))
        masks.append((~called).sum(axis=0))
    output=pd.DataFrame(entries)
    output.to_csv(args.output/"raw_call_evidence.tsv",sep="\t",index=False)
    audit=pd.read_csv(args.calls/"allele_audit.tsv.gz",sep="\t",dtype={"chrom":str})
    sex=audit[audit.chrom.isin(["Z","W"])].groupby("chrom").agg(
        alts=("locus","count"),legacy_complete=("legacy_status",lambda x: x.eq("included").sum()),
        observed_haploid_alts=("haploid_calls",lambda x: x.gt(0).sum()))
    sex.to_csv(args.output/"sex_alt_scope.tsv",sep="\t")
    def bcftools(*args_):
        return subprocess.check_output([args.bcftools,*map(str,args_)],text=True)
    header=bcftools("view","-h",args.raw_vcf)
    fields=[line for line in header.splitlines() if line.startswith("##FORMAT")]
    # Actual field availability among raw diploid GT with missing allele(s),
    # in the first 100 indexed records on each representative chromosome.
    evidence=[]
    for chrom in ("1","5","22","Z","W"):
        process=subprocess.Popen([args.bcftools,"query","-r",chrom,"-f",
            "%POS[\\t%GT:%AD:%GL:%GP:%DP:%GQ]\\n",str(args.raw_vcf)],stdout=subprocess.PIPE,text=True)
        summary={key:0 for key in ("AD","GL","GP","DP","GQ")}
        missing=records=0
        try:
            for line in process.stdout:
                cells=line.rstrip("\n").split("\t")[1:]
                records+=1
                for cell in cells:
                    gt,*values=cell.split(":")
                    if "." in gt and ("/" in gt or "|" in gt):
                        missing+=1
                        for key,value in zip(summary,values,strict=True):
                            summary[key]+=any(token not in ("",".") for token in value.split(","))
                if records==100:
                    break
        finally:
            process.stdout.close()
            process.wait()
        evidence.append(dict(chrom=chrom,records=records,missing_diploid_cells=missing,**summary))
    pd.DataFrame(evidence).to_csv(args.output/"targeted_missing_format.tsv",sep="\t",index=False)
    direct=set(individual.id.astype(str))
    alias_map={}
    if args.aliases:
        aliases=pd.read_csv(args.aliases,sep="\t",dtype=str).fillna("")
        for idx,value in aliases.iterrows():
            for key in ("sample","id","vcf_sample_id"):
                if value.get(key):
                    alias_map.setdefault(value[key],set()).add(idx)
    overlap=[]
    for path in args.snp:
        ids=set(bcftools("query","-l",path).splitlines())
        matched=set().union(*(alias_map.get(key,set()) for key in ids)) if ids else set()
        snp_header=bcftools("view","-h",path)
        overlap.append(dict(file=path.name,samples=len(ids),exact_analysis_ids=len(ids&direct),
                            matched_identity_rows=len(matched),
                            reference=[x for x in snp_header.splitlines() if x.startswith("##reference")]))
    missing=np.sum(masks,axis=0)
    correlation={key:float(np.corrcoef(individual[key],missing)[0,1]) for key in
                 [f"PC{i}" for i in range(1,11)]+["bio3","bio15","bio18","wind","srad","lon","lat"]}
    (args.output/"raw_summary.json").write_text(json.dumps(dict(formats=fields,total_alt=len(audit),
        reported_exclusion=audit.legacy_status.value_counts().to_dict(),snp=overlap,
        individual_missing_pearson=correlation,production=False),indent=2)+"\n")


if __name__=="__main__":
    main()
