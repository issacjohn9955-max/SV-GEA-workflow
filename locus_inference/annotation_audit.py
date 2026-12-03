"""Count overlapping allele-representation annotations among old exclusion reasons."""
import argparse
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"genotype_imputation"))
from experiment import sequence_change


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("legacy",type=Path)
    p.add_argument("audit",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    old=pd.read_csv(a.legacy/"marker_catalog.tsv.gz",sep="\t",usecols=["locus","ref","alt"])
    new=pd.read_csv(a.audit/"allele_audit.tsv.gz",sep="\t",usecols=["locus","legacy_status"])
    merged=old.merge(new,on="locus",validate="one_to_one")
    merged["representation"]=[sequence_change(r,f)[0] for r,f in zip(merged.ref,merged.alt)]
    merged.groupby(["legacy_status","representation"]).size().rename("n_ALT").to_csv(a.out,sep="\t")


if __name__=="__main__":
    main()
