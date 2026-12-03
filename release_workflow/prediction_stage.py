"""Optional spatial prediction with training-fold-only preprocessing and scope receipts."""
import json
import sys

import numpy as np
import pandas as pd

from release_common import ROOT, engine
sys.path.insert(0,str(ROOT/"figures/fig5/scripts"))
from analyze import CONFIG, fit_fold, pairwise_distance, splits, summarize, paired


def predict(args,cfg,out,meta,env,dose,audit):
    chroms=args.chromosomes or ["1"]
    if any(not c.isdecimal() for c in chroms):
        raise ValueError("Choose autosomal chromosomes for prediction")
    wanted=np.flatnonzero((audit.chrom.isin(chroms)&audit.haploid_calls.eq(0)).to_numpy())
    if not args.chromosomes:
        wanted=wanted[audit.position.iloc[wanted].to_numpy()<=10_000_000]
    if not len(wanted):
        raise ValueError("No autosomal prediction markers")
    # The position-only sampling cap precedes any outcome-driven analysis.
    rng=np.random.default_rng(cfg["marker_seed"])
    ix=np.sort(rng.choice(wanted,min(len(wanted),1600),replace=False))
    e=args.environments or cfg["prediction_targets"]
    if not set(e)<=set(cfg["environments"]) or len(set(e))!=len(e):
        raise ValueError("Invalid prediction target scope")
    opt={"inner_folds":4,"min_train_group_fraction":.9,"marker_cap":1600,"alphas":[.1,1,10]}
    legacy=json.loads(CONFIG.read_text())
    y=env[e].to_numpy()
    _,onehot=engine.group_aggregation(meta,env)
    called=onehot.T@np.isfinite(dose[ix].T)
    count=onehot.T@np.nan_to_num(dose[ix].T)
    freq=np.divide(count,2*called,out=np.full_like(count,np.nan),where=called>=3)
    lon=np.deg2rad(env.lon)
    geo=np.column_stack((np.sin(lon),np.cos(lon),env.lat))
    dist=pairwise_distance(env)
    blocks=env.block.to_numpy()
    manifest={"scope":"spatial_prediction_separate_optional","targets":e,"chromosomes":chroms,
              "first_10Mb_chr1":not bool(args.chromosomes),"markers":audit.locus.iloc[ix].tolist()}
    record=out/"targets.json"
    if record.is_file() and json.loads(record.read_text())!=manifest:
        raise ValueError("Prediction checkpoint scope changed")
    engine.atomic_json(manifest,record)
    all_rows=[]
    selected=[]
    for i,(label,tr,te) in enumerate(splits(blocks,blocks,dist,0),1):
        file=out/f"fold_{i:02d}.tsv.gz"
        selection=out/f"selected_{i:02d}.tsv"
        if selection.is_file() and file.is_file():
            all_rows.append(pd.read_csv(file,sep="\t"))
            selected.append(pd.read_csv(selection,sep="\t"))
            continue
        values,info=fit_fold(geo,freq,y,tr,te,blocks,dist,0,opt,legacy)
        rows=[dict(group=env.index[idx],holdout=label,environment=name,model=model,
                   truth=y[idx,j],prediction=v[n,j],PC=choice[j][0],alpha=choice[j][1])
              for model,(v,choice) in values.items() for n,idx in enumerate(te) for j,name in enumerate(e)]
        current=pd.DataFrame(rows)
        current["residual"]=current.truth-current.prediction
        all_rows.append(current)
        alt=ix[np.array(info["outer"]["alt_indices"],dtype=int)]
        chosen=pd.DataFrame({"held_out_block":label,"locus":audit.locus.iloc[alt].to_numpy()})
        selected.append(chosen)
        engine.atomic_tsv(chosen,selection)
        engine.atomic_tsv(current,file)
        engine.log(f"Prediction holdout {i}/34")
    oof=pd.concat(all_rows,ignore_index=True)
    engine.atomic_tsv(oof,out/"predictions.tsv.gz")
    engine.atomic_tsv(summarize(oof),out/"metrics.tsv")
    _,changes=paired(oof,env,legacy)
    engine.atomic_tsv(changes,out/"paired.tsv")
    stability=pd.concat(selected).locus.value_counts().rename_axis("locus").rename("training_fold_count").reset_index()
    engine.atomic_tsv(stability,out/"feature_stability.tsv")
    engine.atomic_json({"held_out_spatial_blocks":len(set(blocks)),"inference_scope":manifest["scope"],
                       "metrics_sha256":engine.sha(out/"metrics.tsv")},out/"complete.json")
