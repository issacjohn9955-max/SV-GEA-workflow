"""Fixed Chr22 window and identical random15 holdouts for the optional official probe."""
import argparse
import json

import numpy as np
import pandas as pd

from src.common import PRIVATE, RESULTS, load_panel, write_json

GT = np.asarray(["0/0","0/1","1/1","./."])
PROBE = PRIVATE/"stici_probe"


def setup():
    PROBE.mkdir(exist_ok=True)
    p=load_panel()
    windows=p["windows"]
    full=np.flatnonzero((p["chrom"][windows[:,0]]==22)&(windows>=0).all(1))
    w=int(full[(len(full)-1)//2])
    sites=windows[w]
    index=pd.Index([f"sv{i}" for i in sites],name="ID")
    train=np.flatnonzero(p["split"]=="train")
    test=np.flatnonzero(p["split"]=="test")
    data=np.load(PRIVATE/"main_predictions.npz")
    keep=(data["mechanism"]==1)&np.isin(data["site"],sites)
    g=p["gt"].copy()
    g[data["sample"][keep],data["site"][keep]]=3
    pd.DataFrame(GT[g[train][:,sites]].T,index=index,columns=[f"train{i}" for i in range(len(train))]).to_csv(PROBE/"reference.tsv",sep="\t")
    pd.DataFrame(GT[g[test][:,sites]].T,index=index,columns=[f"test{i}" for i in range(len(test))]).to_csv(PROBE/"test.tsv",sep="\t")
    write_json(RESULTS/"stici_probe_input.json",dict(window=w,chromosome=22,train=len(train),test=len(test),masks=int(keep.sum()),
               training_original_missing=int((g[train][:,sites]==3).sum()),test_original_missing=int((p["gt"][test][:,sites]==3).sum())))


def summarize():
    metadata=json.loads((RESULTS/"stici_probe_input.json").read_text())
    p=load_panel()
    sites=p["windows"][metadata["window"]]
    test=np.flatnonzero(p["split"]=="test")
    data=np.load(PRIVATE/"main_predictions.npz")
    keep=(data["mechanism"]==1)&np.isin(data["site"],sites)
    gt=data["truth"][keep]
    a,b=np.searchsorted(test,data["sample"][keep]),np.searchsorted(sites,data["site"][keep])
    out=pd.read_csv(PROBE/"official/out/ligated_results.tsv.gz",sep="\t")
    assert list(out.columns)==["ID"]+[f"test{i}" for i in range(len(test))]
    assert out.ID.tolist()==[f"sv{i}" for i in sites]
    raw=out.iloc[:,1:].to_numpy()[b,a]
    pred=np.select([(raw==key)|(raw==f"['{key}']") for key in GT[:3]],[0,1,2],default=-1)
    if not (pred >= 0).any():
        raise ValueError("Official STICI returned no recognizable genotype calls")
    rows=[]
    for label in ["STICI","B0","B1","B2","T1"]:
        y=pred if label=="STICI" else data[label][keep].argmax(1)
        include=(gt!=0)|(y!=0)
        rows.append(dict(model=label,n=len(gt),called=int((y>=0).sum()),accuracy=(gt==y).mean(),
                         nrc=(gt[include]==y[include]).mean()))
    pd.DataFrame(rows).to_csv(RESULTS/"stici_chr22_random15_probe.tsv",sep="\t",index=False)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--summarize",action="store_true")
    summarize() if parser.parse_args().summarize else setup()
