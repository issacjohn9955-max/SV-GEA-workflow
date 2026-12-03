"""Verify, aggregate and adjust stage shards without pooling unrelated methods."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, t

from release_common import ROOT, engine
from marginal import valid_shard
import importlib.util

spec=importlib.util.spec_from_file_location("v3_correction",ROOT/"multi_environment/summarize.py")
correction=importlib.util.module_from_spec(spec)
spec.loader.exec_module(correction)


def read_tsv(path,**kw):
    return pd.read_csv(path,sep="\t",**kw)


def atomic_tsv(frame,path):
    if path.suffix!=".gz":
        engine.atomic_tsv(frame,path)
        return
    temp=path.with_name(path.name+".partial")
    frame.to_csv(temp,sep="\t",index=False,compression={"method":"gzip","compresslevel":4,"mtime":0})
    temp.replace(path)


def association_matrix(source,meta,environment):
    frames=[]
    for c in meta["chromosomes"]:
        if not valid_shard(source,c,environment):
            raise ValueError(f"Corrupt association shard {c}/{environment}")
        path=source/c/f"{environment}.tsv.gz"
        frames.append(read_tsv(path))
    data=pd.concat(frames,ignore_index=True)
    if data.duplicated(["locus","method","pc","k"]).any():
        raise ValueError("Duplicated ALT–method key")
    baseline=[]
    for _,rows in data[data.method.eq("LFMM2_derived_OLS")].groupby(["pc","k"]):
        gc=rows.copy()
        squared=np.square(gc.beta/gc.se)
        inflate=np.median(squared)/chi2.ppf(.5,1)
        if np.isfinite(inflate) and inflate>0:
            gc["method"]="LFMM2_derived_GC"
            gc["p"]=chi2.sf(squared/inflate,1)
            gc["se"]*=np.sqrt(inflate)
            gc["df"]=np.inf
            gc["gc_lambda"]=inflate
            baseline.append(gc)
    if baseline:
        data=pd.concat((data,*baseline),ignore_index=True)
    return data


def build_inventory(catalog,audit,family):
    keep=["locus","chrom","position","end","record_id","ref","alt","alt_index"]
    variants=catalog[keep].merge(audit[["locus","n_called","original_missing_fraction","imputed_fraction",
                                       "allele_denominator","mac"]],on="locus",validate="1:1")
    length=variants.alt.str.len()-variants.ref.str.len()
    variants["sv_length_difference"]=length
    variants["sv_type"]=np.select([~variants.ref.str.fullmatch("[ACGTNacgtn]+")|
                                   ~variants.alt.str.fullmatch("[ACGTNacgtn]+"),
                                   length.gt(0),length.lt(0)],["other","insertion","deletion"],default="complex")
    stats=family[["locus","basic_eligibility","individual_catalog_eligible","group_catalog_eligible",
                  "n_group_individual","n_block_individual","n_group_gls","n_block_gls"]]
    return variants.merge(stats,on="locus",how="left",validate="1:1")


def audit_evidence(out,source,tasks,scope,cfg,defs):
    receipt=json.loads((source/"complete.json").read_text())
    checksum=receipt["receipt_sha256"]
    family=read_tsv(source/"family.tsv.gz")
    keys=set(family.locus)
    if len(keys)!=tasks["registered_alt"]:
        raise ValueError("Registered ALT universe length differs from manifest")
    category=defs.set_index("environment").loc[tasks["environments"],"category"]
    stagefiles={}
    for name in tasks["environments"]:
        for chrom in tasks["chromosomes"]:
            path=source/chrom/f"{name}.tsv.json"
            if checksum.get(f"{chrom}/{name}")!=engine.sha(path):
                raise ValueError("Completed scan receipt hash differs")
        data=association_matrix(source,tasks,name)
        if not data.locus.isin(keys).all() or not data.environment.eq(name).all():
            raise ValueError("Association row outside declared universe")
        for (method,pc,k),g in data.groupby(["method","pc","k"],sort=False):
            stagefiles.setdefault((method,int(pc),int(k)),[])
            key=f"{method}.PC{pc}.K{k}"
            temp=out/"by_environment"/key
            temp.mkdir(parents=True,exist_ok=True)
            path=temp/f"{name}.tsv.gz"
            atomic_tsv(g,path)
            stagefiles[method,int(pc),int(k)].append(path)
    riskfile=ROOT/"docs/multi_environment/data/validation/pc_k_diagnostics.tsv"
    k10=read_tsv(riskfile).query("pc == 5 and k == 10").set_index("environment")
    diagnostics=[]
    untested=[]
    primary=None
    candidates=None
    methods=[]
    for (method,pc,k),paths in stagefiles.items():
        joined=pd.concat([read_tsv(path) for path in paths],ignore_index=True)
        joined=correction.adjust_families(joined,category,len(family))
        critical=t.ppf(.975,joined.df.to_numpy())
        joined["ci95_lo"]=joined.beta-critical*joined.se
        joined["ci95_hi"]=joined.beta+critical*joined.se
        joined["effect_direction"]=np.sign(joined.beta)
        joined["scope"]=scope
        joined["inference_status"]=cfg["risk"]["inference"]
        joined["working_screen"]=np.where(joined.environment.map(k10.provisional_calibration_pass),
                                          "group_GLS_screen_pass","extra_sensitivity")
        joined["interpretation_priority"]=np.where(joined.environment.isin(cfg["risk"]["priority_environment"]),
                                                   "priority_review","standard_exploratory")
        # Leave call/ALT metadata in the indexed catalog to avoid serializing long
        # SV allele strings once per locus × environment × model.
        name=f"{method}.PC{pc}.K{k}.tsv.gz"
        atomic=out/"results"/name
        atomic_tsv(joined,atomic)
        methods.append(dict(method=method,pc=pc,k=k,path=f"results/{name}",sha256=engine.sha(atomic),rows=len(joined)))
        counts=joined.groupby("environment").size().rename("tested").reindex(category.index,fill_value=0)
        diagnostics.append(pd.DataFrame({"environment":counts.index,"tested":counts.values,
            "untestable_or_unreported":len(family)-counts.values,"method":method,"pc":pc,"k":k}))
        is_group=method in (cfg["reference_method"],"partial_rank_nominal")
        qualification="group_catalog_eligible" if is_group else "individual_catalog_eligible"
        for exposure,sub in joined.groupby("environment",sort=False):
            missing=family[~family.locus.isin(sub.locus)]
            if not missing.empty:
                reason=np.where(missing[qualification],"rank_df_leverage_or_variance",
                                "insufficient_group_or_block_coverage")
                untested.append(pd.DataFrame({"locus":missing.locus,"environment":exposure,"method":method,
                                               "pc":pc,"k":k,"reason":reason}))
        if method==cfg["reference_method"] and [pc,k]==cfg["work_spec"]:
            primary=atomic
            candidates=joined[joined.p.le(.001)].copy()
            candidates["environment_cluster"]=candidates.environment.map(defs.set_index("environment").correlation_cluster)
            candidates["evidence_level"]="1_exploratory"
            candidates["independent_validation"]="none"
        # Each method can be streamed independently by downstream consumers.
        del joined
    if primary is None:
        raise ValueError("Missing primary PC5/K10 group GLS output")
    missing=(pd.concat(untested,ignore_index=True) if untested else
             pd.DataFrame(columns=["locus","environment","method","pc","k","reason"]))
    return family,methods,pd.concat(diagnostics,ignore_index=True),primary,candidates,missing


def integrate(a,cfg,out,defs,catalog,audit):
    source=a.out/a.gea_stage
    tasks=json.loads((source/"tasks.json").read_text())
    source_identity=json.loads((source/"identity.json").read_text())
    own_identity=json.loads((out/"identity.json").read_text())
    for name in ("config_sha256","inputs","mode","scope"):
        if source_identity[name]!=own_identity[name]:
            raise ValueError("GEA results differ from requested evidence run identity")
    provenance={"source":str(a.gea_stage),"tasks_sha256":engine.sha(source/"tasks.json"),
                "scan_receipt_sha256":engine.sha(source/"complete.json"),
                "sensitivity_stage":a.sensitivity_stage,"stage_source_sha256":engine.sha(Path(__file__))}
    p=out/"provenance.json"
    if p.exists() and json.loads(p.read_text())!=provenance:
        raise ValueError("Evidence stage scope changed")
    engine.atomic_json(provenance,p)
    (out/"results").mkdir(exist_ok=True)
    family,methods,counts,primary,candidates,missing=audit_evidence(out,source,tasks,source_identity["scope"],cfg,defs)
    full_eligibility=read_tsv(a.out/"prepare/eligibility.tsv.gz",dtype={"chrom":str})
    inventory=build_inventory(catalog,audit,full_eligibility)
    inventory["in_registered_family"]=inventory.locus.isin(family.locus)
    atomic_tsv(inventory,out/"alt_inventory.tsv.gz")
    engine.atomic_tsv(counts,out/"family_counts.tsv")
    atomic_tsv(missing,out/"untested_pairs.tsv.gz")
    candidates=candidates.merge(inventory,on="locus",how="left",validate="m:1")
    candidates["region_id"]=candidates.chrom+"_"+((candidates.position-1)//100_000).astype(str)
    candidates["missing_risk"]=np.where(candidates.original_missing_fraction>.10,"priority_review","unresolved")
    candidates["missing_sensitivity"]="pending"
    candidates["functional_annotation"]="pending"
    supporting={}
    for entry in methods:
        if entry["method"]==cfg["reference_method"] or entry["method"]=="LFMM2_derived_GC":
            continue
        data=read_tsv(out/entry["path"],usecols=["locus","environment","beta","p"])
        match=candidates[["locus","environment","beta"]].merge(data,on=["locus","environment"],
                                                                suffixes=("_GLS","_comparison"))
        for row in match.itertuples():
            if abs(row.beta_GLS)>0 and np.sign(row.beta_GLS)==np.sign(row.beta_comparison) and row.p<=.05:
                supporting.setdefault((row.locus,row.environment),[]).append(entry["method"])
    candidates["within_cohort_support"]=[",".join(sorted(set(supporting.get(k,[])))) for k in
                                        zip(candidates.locus,candidates.environment)]
    candidates["sensitivity_configurations_matched"]=""
    if a.sensitivity_stage:
        second=a.out/a.sensitivity_stage
        stasks=json.loads((second/"tasks.json").read_text())
        side=json.loads((second/"identity.json").read_text())
        if any(side[k]!=source_identity[k] for k in ("mode","config_sha256","inputs")):
            raise ValueError("Sensitivity scan identity differs")
        left=[]
        for exposure in set(candidates.environment)&set(stasks["environments"]):
            side_results=association_matrix(second,stasks,exposure)
            side_results=side_results[side_results.method.eq(cfg["reference_method"])]
            left.append(side_results[["locus","environment","pc","k","beta","p","se","df"]])
        if left:
            side_effect=pd.concat(left,ignore_index=True).merge(candidates[["locus","environment","beta"]],
                         on=["locus","environment"],suffixes=("_sensitivity","_work"))
            side_effect["same_direction"]=np.sign(side_effect.beta_work)==np.sign(side_effect.beta_sensitivity)
            engine.atomic_tsv(side_effect,out/"candidate_sensitivity.tsv")
            matched=side_effect.assign(spec=side_effect.pc.astype(str)+"/"+side_effect.k.astype(str)).groupby(
                ["locus","environment"]).spec.agg(",".join)
            candidates["sensitivity_configurations_matched"]=matched.reindex(pd.MultiIndex.from_frame(
                candidates[["locus","environment"]])).fillna("").to_numpy()
    engine.atomic_tsv(candidates,out/"exploratory_candidates.tsv")
    by_region=candidates.groupby(["region_id","environment_cluster"],dropna=False).agg(
        alt_count=("locus","nunique"),pair_count=("locus","size"),lead_raw_p=("p","min")).reset_index()
    engine.atomic_tsv(by_region,out/"regional_priorities.tsv")
    engine.atomic_tsv(candidates[["locus","chrom","position","end","sv_type","environment","functional_annotation"]],
                      out/"annotation_input.tsv")
    # A manifest-backed primary link serves established figure inputs.
    old=out/"associations.tsv.gz"
    if old.exists():
        old.unlink()
    old.symlink_to(primary.relative_to(out))
    files=["associations.tsv.gz","alt_inventory.tsv.gz","family_counts.tsv","exploratory_candidates.tsv",
           "regional_priorities.tsv","annotation_input.tsv","untested_pairs.tsv.gz"]
    engine.atomic_json({"scope":source_identity["scope"],"production":a.mode=="production",
        "formal_statistical_acceptance":False,"genotype_version":cfg["genotype_version"],
        "environment_version":cfg["environment_version"],"work_spec":cfg["work_spec"],
        "config_sha256":source_identity["config_sha256"],"input_manifest_sha256":source_identity["inputs"],
        "environments":tasks["environments"],"chromosomes":tasks["chromosomes"],
        "observed_family_alt":len(family),"cross_environment_total":len(family)*len(tasks["environments"]),
        "method_results":methods,"outputs_sha256":{n:engine.sha(out/n) for n in files},
        "untestable_policy":"Register in atlas and use implicit P=1 within selected family"},
        out/"manifest.json")
    engine.atomic_json({"manifest_sha256":engine.sha(out/"manifest.json")},out/"complete.json")
