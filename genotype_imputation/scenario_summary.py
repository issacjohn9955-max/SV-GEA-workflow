"""Recompute the prespecified imputation metrics across all masked scenarios."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from metrics import metrics
from validation_gate import pass_cell


def calculate(receipt):
    cfg = json.loads(receipt.read_text())
    d = np.load(receipt.with_name("evaluation.npz"))
    truth, pred, marker, gp = (d[k] for k in ("truth","predicted","variant","gp"))
    n = int(marker.max()+1)
    gp_finite = np.isfinite(gp).all(axis=1)
    ds = np.where(gp_finite,gp[:,1]+2*gp[:,2],pred)
    calls = dict(modal=d["baseline"],model=pred)
    if gp_finite.any():
        accepted = pass_cell(gp,d["freq"],d["marker_missing"])
        calls["selected_rule"] = np.where(accepted,pred,-1)
        for threshold in (.50,.70,.80,.90,.95,.99):
            calls[f"threshold_{threshold:.2f}"] = np.where(gp.max(axis=1)>=threshold,pred,-1)
    for label, prediction in calls.items():
        yield dict(job=receipt.parent.name, method=label, **cfg,
                   **metrics(truth,prediction,prediction if label=="modal" else ds,marker,n))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",type=Path,nargs="+",required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    out=[]
    for root in args.runs:
        for r in sorted(root.rglob("complete.json")):
            out.extend(dict(batch=root.name,**row) for row in calculate(r))
    pd.DataFrame(out).to_csv(args.output,sep="\t",index=False)


if __name__=="__main__":
    main()
