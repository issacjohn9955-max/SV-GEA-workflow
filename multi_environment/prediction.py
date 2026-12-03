"""Use the archived Chr1 genotype inputs to validate new Fig. 5 climate targets."""
import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"figures/fig5/scripts"))
from analyze import CONFIG, fit_fold, observed, pairwise_distance, splits, summarize

from run import atomic_json, atomic_tsv, sha

TARGETS=("bio1","bio15","bio18","wind_coldest","srad_wettest","vapr_driest","elev")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--environment",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--targets",nargs="+",default=list(TARGETS))
    a=p.parse_args()
    sites,freq,_,settings=observed()
    groups=pd.read_csv(a.environment/"groups.tsv",sep="\t",index_col="group").loc[sites.index]
    if not group_keys_match(groups,sites):
        raise ValueError("Climate panel changes the archived pilot group design")
    if len(set(a.targets))!=len(a.targets) or any(v not in groups for v in a.targets):
        raise ValueError("Invalid Fig. 5 target manifest")
    env=groups[a.targets].to_numpy()
    lon=np.deg2rad(sites.lon)
    geo=np.column_stack((np.sin(lon),np.cos(lon),sites.lat))
    dist=pairwise_distance(sites)
    blocks=sites.block.to_numpy()
    cfg=json.loads(CONFIG.read_text())
    a.output.mkdir(parents=True,exist_ok=True)
    receipt=a.output/"inputs.json"
    fingerprint={"scope":"PILOT_EXPLORATORY_CHR1_1_10MB","targets":a.targets,"input_sha256":sha(a.environment/"groups.tsv"),
                 "source":sha(Path(__file__)),"group_order":sites.index.tolist(),"alt_count":len(freq.columns),
                 "fold_configuration":cfg,"model_settings":settings["ml"],"production":False}
    if receipt.is_file() and json.loads(receipt.read_text())!=fingerprint:
        raise ValueError("Prediction checkpoint incompatible with requested inputs")
    atomic_json(fingerprint,receipt)
    results=[]
    for i,(label,tr,te) in enumerate(splits(blocks,blocks,dist,0),1):
        output=a.output/f"fold_{i:02d}.tsv"
        if output.is_file():
            results.append(pd.read_csv(output,sep="\t"))
            continue
        pred,audit=fit_fold(geo,freq.to_numpy(),env,tr,te,blocks,dist,0,settings["ml"],cfg)
        rows=[{"group":sites.index[row],"holdout":label,"environment":name,"model":model,
               "truth":env[row,j],"prediction":value[k,j],"pcs":choices[j][0],"alpha":choices[j][1]}
              for model,(value,choices) in pred.items() for k,row in enumerate(te) for j,name in enumerate(a.targets)]
        frame=pd.DataFrame(rows)
        with gzip.open(output.with_suffix(".audit.partial"),"wt") as f:
            json.dump(audit,f)
        output.with_suffix(".audit.partial").replace(output.with_suffix(".audit.json.gz"))
        atomic_tsv(frame,output)
        results.append(frame)
        print(f"Finished held-out spatial block {i}/34",flush=True)
    oof=pd.concat(results,ignore_index=True)
    score=summarize(oof)
    atomic_tsv(oof,a.output/"predictions.tsv")
    atomic_tsv(score,a.output/"metrics.tsv")
    atomic_json({"groups":len(groups),"blocks":len(set(blocks)),"targets":a.targets,
                 "prediction_rows":len(oof),"metrics_sha256":sha(a.output/"metrics.tsv")},a.output/"complete.json")


def group_keys_match(groups, sites):
    return (groups.block.equals(sites.block) and
            np.allclose(groups[["lon","lat"]],sites[["lon","lat"]],atol=1e-10,rtol=0))


if __name__=="__main__":
    main()
