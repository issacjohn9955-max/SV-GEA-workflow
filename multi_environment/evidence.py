"""Validate evidence promotions under discovery–validation; names alone cannot promote."""
import argparse
import hashlib
from pathlib import Path

import pandas as pd


def attach(frame,ledger,review_root):
    """Review artifacts are immutable, relative files tied to an ALT–exposure key."""
    key=["locus","environment"]
    required=[*key,"level","evidence_type","receipt_file","receipt_sha256","cohort_id"]
    if not set(required).issubset(ledger) or ledger.duplicated([*key,"level"]).any():
        raise ValueError("Malformed evidence ledger or duplicated promotion")
    if frame.duplicated(key).any():
        raise ValueError("Evidence input must contain a single declared discovery specification")
    output=frame.copy()
    output["evidence_level"]=1
    output["independent_evidence"]="none"
    known=set(map(tuple,output[key].to_numpy()))
    for i,part in ledger.groupby(key):
        if i not in known:
            raise ValueError(f"Evidence does not link to a discovery row: {i}")
        rows=part.sort_values("level")
        levels=rows.level.tolist()
        if levels!=list(range(2,max(levels)+1)) or max(levels)>4:
            raise ValueError(f"Evidence promotions must be consecutive: {i}")
        result=output.locus.eq(i[0])&output.environment.eq(i[1])
        for row in rows.itertuples(index=False):
            f=(review_root/row.receipt_file).resolve()
            if not f.is_relative_to(review_root.resolve()) or not f.is_file():
                raise ValueError("Missing review receipt")
            with f.open("rb") as stream:
                if hashlib.file_digest(stream,"sha256").hexdigest()!=row.receipt_sha256:
                    raise ValueError("Evidence review checksum differs")
            if row.level==2 and (row.evidence_type!="calibrated_statistics" or
                                 not output.loc[result,"inference_status"].eq("production_model_reviewed").all()):
                raise ValueError("An uncalibrated discovery cannot enter level 2")
            if row.level==3 and row.evidence_type!="missingness_and_spatial_sensitivity":
                raise ValueError("Level 3 requires missingness and spatial robustness receipts")
            if row.level==4:
                if row.evidence_type not in ("external_cohort","independent_genotyping","experiment") or not row.cohort_id:
                    raise ValueError("Within-cohort model agreement alone cannot enter level 4")
                if row.evidence_type=="external_cohort" and row.cohort_id=="frozen_gea_1505":
                    raise ValueError("An external cohort cannot be the discovery cohort")
                output.loc[result,"independent_evidence"]=row.evidence_type
            output.loc[result,"evidence_level"]=row.level
    return output


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("discovery","ledger","review-root","output"):
        p.add_argument(f"--{name}",type=Path,required=True)
    args=p.parse_args()
    data=pd.read_csv(args.discovery,sep="\t")
    ledger=pd.read_csv(args.ledger,sep="\t",keep_default_na=False)
    attach(data,ledger,args.review_root).to_csv(args.output,sep="\t",index=False)


if __name__=="__main__":
    main()
