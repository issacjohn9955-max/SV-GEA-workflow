"""Verify published validation summaries against independent replicate rows."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--traceability",type=Path)
    a=p.parse_args()
    keys=["climate","mechanism","method","case"]
    for label,total in (("screen",48),("holdout",144)):
        data=pd.read_csv(a.data/f"{label}_replicates.tsv.gz",sep="\t")
        assert data.rep.nunique()==total
        assert not data.duplicated([*keys,"rep"]).any()
        metrics=["mean_environment_fdp","any_rejection","coverage","power_0.2","power_1.2"]
        expected=data.groupby(keys)[metrics].mean().sort_index()
        output=pd.read_csv(a.data/f"{label}_summary.tsv",sep="\t").set_index(keys).sort_index()[metrics]
        pd.testing.assert_frame_equal(expected,output)
        assert int(data.climate.eq("observed").sum())==len(data)//2
    raw=pd.read_csv(a.data/"raw_call_evidence.tsv",sep="\t")
    assert raw.cells.sum()==79200*1505
    assert raw.loc[raw.status.eq("missing_both"),"cells"].sum()==3802450
    snp=pd.read_csv(a.data/"snp_pilot.tsv",sep="\t")
    assert snp.masked.nunique()==1
    np.testing.assert_allclose(snp.coverage,snp.accepted/snp.masked)
    if a.traceability:
        check=pd.read_csv(a.traceability,sep="\t",usecols=["locus","group_gls_status","individual_status",
            "evidence_tier","significance_status"])
        assert len(check)==79173 and check.locus.is_unique
        assert check.group_gls_status.eq("eligible").sum()==65486
        assert check.individual_status.eq("eligible").sum()==66082
        assert check.significance_status.eq("production_pending").all()
        with a.traceability.open("rb") as f:
            print("ALT traceability SHA-256",hashlib.file_digest(f,"sha256").hexdigest())
    print("PASS: replicate summaries, raw cell count, SNP denominators and ALT traceability")


if __name__=="__main__":
    main()
