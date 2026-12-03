"""Extract and audit a versioned WorldClim panel at the frozen group coordinates."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import median_abs_deviation

BIO = (
    ("Annual mean temperature","°C"),("Mean diurnal range","°C"),
    ("Isothermality","%"),("Temperature seasonality (SD × 100)","°C × 100"),
    ("Maximum temperature of warmest month","°C"),("Minimum temperature of coldest month","°C"),
    ("Annual temperature range","°C"),("Mean temperature of wettest quarter","°C"),
    ("Mean temperature of driest quarter","°C"),("Mean temperature of warmest quarter","°C"),
    ("Mean temperature of coldest quarter","°C"),("Annual precipitation","mm"),
    ("Precipitation of wettest month","mm"),("Precipitation of driest month","mm"),
    ("Precipitation seasonality (coefficient of variation)","%"),
    ("Precipitation of wettest quarter","mm"),("Precipitation of driest quarter","mm"),
    ("Precipitation of warmest quarter","mm"),("Precipitation of coldest quarter","mm"),
)
QUARTERS = ("warmest","coldest","wettest","driest")
ATMOSPHERE = {"wind":("Wind speed","m/s",1), "srad":("Solar radiation","W/m²",86.4),
              "vapr":("Water vapor pressure","kPa",1)}
LEGACY = ("bio3","bio15","bio18","wind","srad")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def quarter_indices(temperature, precipitation):
    windows=(np.arange(12)[:,None]+np.arange(3))%12
    warmth=temperature[:,windows].mean(axis=2)
    rain=precipitation[:,windows].sum(axis=2)
    starts=np.array([warmth.argmax(1),warmth.argmin(1),rain.argmax(1),rain.argmin(1)]).T
    ties=np.column_stack([np.isclose(matrix, values[:,None],rtol=0,atol=1e-9).sum(axis=1)
                         for matrix,values in ((warmth,warmth.max(1)),(warmth,warmth.min(1)),
                                               (rain,rain.max(1)),(rain,rain.min(1)))])
    return windows[starts],ties


def extract(groups, rasters):
    row=np.floor((90-groups.lat)*12).to_numpy(int)
    col=np.floor((180+groups.lon)*12).to_numpy(int)
    if len(set(zip(row,col)))!=84 or (row<0).any() or (row>=2160).any() or (col<0).any() or (col>=4320).any():
        raise ValueError("Unexpected WorldClim dimensions or duplicated group raster cell")
    source=[]
    def read(layer):
        path=rasters/f"wc2.1_5m_{layer}.tif"
        with Image.open(path) as raster:
            scale=raster.tag_v2[33550]
            tie=raster.tag_v2[33922]
            if raster.size!=(4320,2160) or not np.allclose(scale[:2],1/12) or tie[3:5]!=(-180,90):
                raise ValueError(f"Unexpected raster grid {path.name}")
            v=np.asarray(raster)[row,col].astype(float)
            nodata=float(str(raster.tag_v2.get(42113,"-3.4028234663852886e+38")).strip("\x00"))
            if not np.all(np.isfinite(v)&(v>-1e25)&(v!=nodata)&(v!=-9999)):
                raise ValueError(f"Unresolved group raster cell in {path.name}")
        source.append({"raster":path.name,"bytes":path.stat().st_size,"sha256":digest(path)})
        return v
    def month(layer):
        return np.column_stack([read(f"{layer}_{i:02d}") for i in range(1,13)])
    temperature,precipitation=month("tavg"),month("prec")
    windows,ties=quarter_indices(temperature,precipitation)
    result=groups[["group","lon","lat","block","n_samples"]].copy()
    definitions=[]
    for i,(meaning,unit) in enumerate(BIO,1):
        result[f"bio{i}"]=read(f"bio_{i}")
        definitions.append((f"bio{i}","temperature" if i<12 else "precipitation",meaning,unit,
                            f"wc2.1_5m_bio_{i}.tif","published raster cell"))
    for key,(meaning,unit,factor) in ATMOSPHERE.items():
        values=month(key)/factor
        result[key]=values.mean(axis=1)
        src=f"wc2.1_5m_{key}_01..12.tif"
        definitions.append((key,key,"Annual mean "+meaning.lower(),unit,src,"unweighted mean of 12 monthly normals"))
        for j,q in enumerate(QUARTERS):
            name=f"{key}_{q}"
            result[name]=np.take_along_axis(values,windows[:,j],axis=1).mean(axis=1)
            definitions.append((name,key,f"{meaning} in {q} continuous local quarter",unit,src,
                                f"mean of three months of local {q} quarter; circular month indexing"))
    result["elev"]=read("elev")
    definitions.append(("elev","topography","Elevation","m","wc2.1_5m_elev.tif","published raster cell"))
    definitions=pd.DataFrame(definitions,columns=["environment","category","definition","unit","raster","derivation"])
    periods=result[["group"]].copy()
    periods["raster_row_0based"],periods["raster_column_0based"]=row,col
    for j,q in enumerate(QUARTERS):
        periods[q+"_months"]=["-".join(str(m+1) for m in v) for v in windows[:,j]]
        periods[q+"_ties"]=ties[:,j]
    return result,definitions,periods,pd.DataFrame(source)


def spatial_weights(group):
    lon,lat=np.radians(group[["lon","lat"]].to_numpy()).T
    hav=np.sin((lat[:,None]-lat)/2)**2+np.cos(lat[:,None])*np.cos(lat)*np.sin((lon[:,None]-lon)/2)**2
    distance=12742*np.arcsin(np.sqrt(np.clip(hav,0,1)))
    weights=np.zeros_like(distance)
    weights[np.arange(len(distance))[:,None],np.argsort(distance,axis=1)[:,1:5]]=1
    return (weights+weights.T)/2


def design_qc(group, definitions, group_pc, individual, samples, output):
    names=definitions.environment.tolist()
    pcs=[f"PC{i}" for i in range(1,11)]
    env=group[names]
    z=(env-env.mean())/env.std()
    pearson,spearman=env.corr(),env.corr(method="spearman")
    tree=linkage(squareform(np.clip(1-abs(spearman),0,2),checks=False),method="complete")
    definitions["correlation_cluster"]=fcluster(tree,.2,criterion="distance")
    pd.DataFrame(tree,columns=["child_a","child_b","distance","count"]).to_csv(output/"clustering.tsv",sep="\t",index=False)
    for name,table in (("pearson",pearson),("spearman",spearman),
                       ("pc_pearson",env.join(group_pc[pcs]).corr().loc[names,pcs]),
                       ("pc_spearman",env.join(group_pc[pcs]).corr(method="spearman").loc[names,pcs])):
        table.to_csv(output/f"{name}.tsv",sep="\t")
    u,s,v=np.linalg.svd(z,full_matrices=False)
    pd.DataFrame(u[:,:10]*s[:10],index=group.group,columns=pcs).to_csv(output/"environment_pca.tsv",sep="\t")
    pd.DataFrame(v.T,index=names).to_csv(output/"environment_pca_loadings.tsv",sep="\t")
    pd.DataFrame({"component":np.arange(1,len(s)+1),"pve":s**2/sum(s**2)}).to_csv(output/"environment_pve.tsv",sep="\t",index=False)
    w=spatial_weights(group)
    moran=(z.to_numpy()*(w@z)).sum(0)/(z.to_numpy()**2).sum(0)*len(z)/w.sum()
    diagnostic=[]
    for name in names:
        values=env[name].to_numpy()
        rec={"environment":name,"missing":int(np.isnan(values).sum()),"min":min(values),
             "p05":np.quantile(values,.05),"median":np.median(values),"p95":np.quantile(values,.95),
             "max":max(values),"distinct":len(np.unique(values))}
        mad=median_abs_deviation(values,scale="normal")
        rec["robust_outliers_4mad"]=int((abs(values-np.median(values))>4*mad).sum()) if mad>0 else 0
        for k in (5,10):
            cov=pd.concat([group[["lon","lat"]],group_pc[pcs[:k]]],axis=1)
            cov=(cov-cov.mean())/cov.std()
            X=np.column_stack((np.ones(len(env)),cov))
            e=z[name].to_numpy()
            fitted=X@np.linalg.lstsq(X,e,rcond=None)[0]
            rec[f"vif_pc{k}_geography"]=float((e@e)/max(np.sum((e-fitted)**2),1e-15))
        diagnostic.append(rec)
    diag=pd.DataFrame(diagnostic)
    diag["moran_I_4nn"]=moran
    diag.to_csv(output/"environment_qc.tsv",sep="\t",index=False)

    # Deterministic representatives for multivariable work, favor interpretable
    # frozen variables and annual summaries. Every factor remains in the marginal family.
    preferred=[*LEGACY,"bio1","bio12","vapr","elev"]
    representatives=[]
    for i in [*preferred,*(v for v in names if v not in preferred)]:
        if all(abs(spearman.loc[i,j])<.8 for j in representatives):
            candidate=[*representatives,i]
            if np.linalg.cond(z[candidate])<=10:
                representatives.append(i)
    full=np.column_stack((np.ones(len(z)),z))
    reduced=np.column_stack((np.ones(len(z)),z[representatives]))
    design={"all_factor_count":len(names),"all_rank_with_intercept":int(np.linalg.matrix_rank(full)),
            "all_condition":float(np.linalg.cond(full)),"nonredundant":representatives,
            "nonredundant_rank_with_intercept":int(np.linalg.matrix_rank(reduced)),
            "nonredundant_condition":float(np.linalg.cond(reduced))}
    (output/"multivariable_design.json").write_text(json.dumps(design,indent=2)+"\n")
    df=individual.merge(samples[["sample","population_category"]],on="sample",validate="1:1")
    summary=(df.groupby("population_category")[names].agg(["count","min","median","max"]).stack(level=0).reset_index()
             .rename(columns={"level_1":"environment"}))
    group_summary=df.groupby("population_category").group.nunique().rename("n_environment_groups")
    summary.join(group_summary,on="population_category").to_csv(output/"population_gradient.tsv",sep="\t",index=False)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("frozen","rasters","group-pcs","sample-qc","output"):
        p.add_argument(f"--{key}",type=Path,required=True)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    groups=pd.read_csv(a.frozen/"groups.tsv",sep="\t")
    frozen=pd.read_csv(a.frozen/"environment.tsv",sep="\t")
    group_pc=pd.read_csv(a.group_pcs,sep="\t").set_index("id").loc[groups.group].reset_index(drop=True)
    samples=pd.read_csv(a.sample_qc,sep="\t")
    if len(groups)!=84 or len(frozen)!=1505 or groups.group.duplicated().any() or frozen["sample"].duplicated().any():
        raise ValueError("Unexpected frozen group or sample identifiers")
    if (frozen.groupby("group").size().reindex(groups.group).to_numpy()!=groups.n_samples).any():
        raise ValueError("Frozen sample-to-group mapping disagrees with group counts")
    check=frozen[["group","lon","lat","block"]].drop_duplicates().merge(
        groups[["group","lon","lat","block"]],on="group",suffixes=("_sample","_group"),validate="1:1")
    for field in ("lon","lat","block"):
        if not check[field+"_sample"].equals(check[field+"_group"]):
            raise ValueError(f"Frozen {field} alignment mismatch")
    group,definitions,quarters,source=extract(groups,a.rasters)
    differences=(group[list(LEGACY)]-groups[list(LEGACY)]).abs().max()
    if (differences>1e-4).any():
        raise ValueError(f"Legacy environment verification failed: {differences.to_dict()}")
    individual=frozen[["sample","group","lon","lat","block"]].merge(
        group[["group",*definitions.environment]],on="group",validate="m:1")
    for table,name in ((group,"groups"),(individual,"individual"),(quarters,"quarters"),(source,"rasters")):
        table.to_csv(a.output/f"{name}.tsv",sep="\t",index=False)
    design_qc(group,definitions,group_pc,individual,samples,a.output)
    definitions.to_csv(a.output/"variables.tsv",sep="\t",index=False)
    checks={x.name:digest(x) for x in sorted(a.output.glob("*.tsv"))}
    receipt={"version":"wc21_5m_35_v1","normal_period":"1970–2000","resolution_arcmin":5,
             "individuals":len(individual),"groups":len(group),"blocks":group.block.nunique(),
             "environments":len(definitions),"missing_group_values":0,"rasters":len(source),
             "max_absolute_difference_for_original_five":differences.to_dict(),
             "quarter_rule":"all 12 circular windows; mean tavg or sum prec; earliest start on exact ties",
             "sha256":checks,"frozen_environment_sha256":digest(a.frozen/"environment.tsv")}
    (a.output/"manifest.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps({k:v for k,v in receipt.items() if k!="sha256"},indent=2))


if __name__=="__main__":
    main()
