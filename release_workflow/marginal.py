"""Re-use audited marginal methods with chromosome checkpoints and frozen PC5/K10."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import multiprocessing
from pathlib import Path
import resource
import time

import numpy as np
import pandas as pd

from release_common import ROOT, engine

STATE=engine.STATE


def prepare(out,cfg,paths,env,definition,meta,audit,catalog,dose,pc):
    avg,onehot=engine.group_aggregation(meta,env)
    if not np.array_equal(onehot.sum(0),env.n_samples):
        raise ValueError("Frozen group count disagrees with call design")
    markers=pd.read_csv(paths["markers"],sep="\t",usecols=["marker"]).marker
    keys={name:engine.sha(paths[name]) for name in ("markers","audit","dosage")}
    keys["solver"]=engine.sha(ROOT/"locus_inference/scan.py")
    gram,grams,sizes=engine.prepare_grams(dose,audit,markers,out,keys)
    shape=cfg["eligibility"]
    actual=(engine.MIN_INDIVIDUALS,engine.MIN_GROUPS,engine.MIN_BLOCKS,
            engine.MIN_GROUP_RESIDUAL_DF,engine.MIN_MAC,3)
    assigned=tuple(shape[name] for name in ("min_individuals","min_groups","min_blocks","min_group_residual_df",
                                            "min_mac","min_per_group"))
    if assigned!=actual or not shape["autosomes_only"]:
        raise ValueError("Qualification rules differ from the reviewed estimator")
    reasons=np.select([~audit.chrom.str.fullmatch(r"[1-9][0-9]*"),~audit.variable,audit.haploid_calls.gt(0),
                       audit.mac.lt(shape["min_mac"]),audit.n_called.lt(shape["min_individuals"])],
                      ["sex_or_other_chromosome","invariant_or_uncalled","uncertain_ploidy","low_MAC",
                       "too_few_individuals"],default="candidate")
    eligible=audit.assign(basic_eligibility=reasons)
    # Preserve all loci and record method-independent observed coverage.
    blocks=pd.get_dummies(env.block).to_numpy(dtype=np.int16)
    n=len(eligible)
    env_n,block_n,env_g,block_g=[np.zeros(n,dtype=np.int16) for _ in range(4)]
    for i in range(0,n,2048):
        j=min(i+2048,n)
        mask=np.isfinite(dose[i:j])
        count=mask@onehot
        ind=count>0
        grp=count>=shape["min_per_group"]
        env_n[i:j],env_g[i:j]=ind.sum(1),grp.sum(1)
        block_n[i:j],block_g[i:j]=((ind@blocks)>0).sum(1),((grp@blocks)>0).sum(1)
    eligible["n_group_individual"],eligible["n_block_individual"]=env_n,block_n
    eligible["n_group_gls"],eligible["n_block_gls"]=env_g,block_g
    eligible["individual_catalog_eligible"]=(eligible.basic_eligibility.eq("candidate")&
            (env_n>=shape["min_groups"])&(block_n>=shape["min_blocks"]))
    eligible["group_catalog_eligible"]=(eligible.basic_eligibility.eq("candidate")&
            (env_g>=shape["min_groups"])&(block_g>=shape["min_blocks"]))
    engine.atomic_tsv(eligible,out/"eligibility.tsv.gz")
    engine.atomic_json({"n_catalog":n,"structural_markers":sum(sizes.values()),
        "possible_individuals":int(eligible.individual_catalog_eligible.sum()),
        "possible_gls":int(eligible.group_catalog_eligible.sum()),
        "sha256":engine.sha(out/"eligibility.tsv.gz")},out/"complete.json")
    return avg,onehot,gram,grams,eligible


def load_preparation(out,identity,cfg,paths,env,definition,meta,audit,catalog,dose,pc):
    if json.loads((out/"identity.json").read_text())!=identity:
        raise ValueError("Prepared data mismatch")
    receipt=json.loads((out/"complete.json").read_text())
    if engine.sha(out/"eligibility.tsv.gz")!=receipt["sha256"]:
        raise ValueError("Prepared eligibility checksum differs")
    avg,onehot=engine.group_aggregation(meta,env)
    keys={name:engine.sha(paths[name]) for name in ("markers","audit","dosage")}
    keys["solver"]=engine.sha(ROOT/"locus_inference/scan.py")
    gram,grams,_=engine.prepare_grams(dose,audit,None,out,keys)
    eligible=pd.read_csv(out/"eligibility.tsv.gz",sep="\t",dtype={"chrom":str})
    return avg,onehot,gram,grams,eligible


def configure_state(cfg,meta,env,pc,dose,audit,avg,onehot,gram,grams):
    dist=engine.distances(env)
    explic={k:meta[[f"PC{i}" for i in range(1,k+1)]+cfg["geography"]].to_numpy() for k in (5,10)}
    exp=env.loc[meta.group,cfg["environments"]].reset_index(drop=True)
    STATE.update(meta=meta,env=exp,groups=env,group_external=pc.PC11.to_numpy(),onehot=onehot,avg=avg,
        dist=dist,kernel=.95*np.exp(-dist/500)+.05*np.eye(len(env)),audit=audit,dose=dose,
        gram=gram,grams=grams,explicit=explic)


def valid_shard(folder,chrom,env):
    path=folder/chrom/f"{env}.tsv.gz"
    receipt=path.with_suffix(".json")
    if not path.is_file() or not receipt.is_file():
        return False
    try:
        return json.loads(receipt.read_text()).get("sha256")==engine.sha(path)
    except (ValueError,OSError):
        return False


def run_chromosome(job):
    chrom,indices,envs,specs,folder=job
    s=STATE
    pending=[e for e in envs if not valid_shard(folder,chrom,e)]
    if not pending:
        return []
    start=time.monotonic()
    matrix=s["gram"]-s["grams"].get(chrom,0)
    dest=folder/chrom
    dest.mkdir(exist_ok=True)
    timings=[]
    errors=[]
    models={}
    tables={}
    elapsed={}
    for name in pending:
        tick=time.monotonic()
        try:
            x=engine.zscore(s["env"][name].to_numpy())
            factors={pc:engine.gram_latent(matrix,np.column_stack((x,s["explicit"][pc])),
                       max(k for p,k in specs if p==pc))[0] for pc in set(p for p,k in specs)}
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            errors.append({"chromosome":chrom,"environment":name,"error":repr(exc)})
            engine.log(f"FAIL {chrom}/{name} {exc}")
            continue
        models[name]=(x,[(pc,k,np.column_stack((s["explicit"][pc],factors[pc][:,:k]))) for pc,k in specs])
        tables[name]=[]
        elapsed[name]=time.monotonic()-tick
    failed=set()
    # Keep finitely many mask batches resident. A mask's frequencies and
    # Cholesky factorizations are shared for every requested exposure.
    from itertools import islice
    batches=iter(engine.build_batches(s["dose"],indices,s["onehot"],s["groups"],s["dist"],s["audit"]))
    while block:=list(islice(batches,24)):
        for name,(x,factors) in models.items():
            if name in failed:
                continue
            tick=time.monotonic()
            try:
                result=[]
                for pc,k,nuisance in factors:
                    result.extend(engine.individual_results(block,x,nuisance,pc,k))
                    result.extend(engine.group_results(block,x,nuisance,pc,k))
                if result:
                    tables[name].append(pd.concat(result,ignore_index=True))
            except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
                failed.add(name)
                errors.append({"chromosome":chrom,"environment":name,"error":repr(exc)})
                engine.log(f"FAIL {chrom}/{name} {exc}")
            elapsed[name]+=time.monotonic()-tick
    for name in sorted(set(models)-failed):
        tick=time.monotonic()
        tab=tables[name]
        data=pd.concat(tab,ignore_index=True) if tab else pd.DataFrame(columns=ROW_COLUMNS)
        data=data.drop_duplicates(["locus_index","method","pc","k"])
        data["environment"]=name
        data["locus"]=s["audit"].locus.to_numpy()[data.locus_index.to_numpy(dtype=int)]
        target=dest/f"{name}.tsv.gz"
        try:
            engine.atomic_tsv(data,target)
            elapsed[name]+=time.monotonic()-tick
            engine.atomic_json({"rows":len(data),"sha256":engine.sha(target),"wall_seconds":elapsed[name]},
                               target.with_suffix(".json"))
        except (ValueError,OSError,RuntimeError) as exc:
            errors.append({"chromosome":chrom,"environment":name,"error":repr(exc)})
            engine.log(f"FAIL {chrom}/{name} {exc}")
            continue
        timings.append({"chromosome":chrom,"environment":name,"wall_seconds":elapsed[name],
                        "rss_mib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,"rows":len(data)})
        engine.log(f"DONE {chrom}/{name} {len(data)} rows {elapsed[name]:.2f} s")
    engine.atomic_json({"total_wall_seconds":time.monotonic()-start,"timings":timings,"errors":errors},
                       dest/"last_attempt.json")
    return errors


ROW_COLUMNS=["locus_index","method","pc","k","p","beta","se","df","rank","n_individuals","n_groups","n_blocks",
             "condition","residual_moran_I","residual_abs_pc11_r"]


def selection(cfg,mode,stage,chromosomes,environment,eligibility,full_chromosome,loci):
    if stage=="sensitivity":
        envs=environment or cfg["sensitivity"]["default_environments"]
        spec=[tuple(s) for s in cfg["sensitivity_specs"]]
    else:
        envs=environment or cfg["environments"]
        spec=[tuple(cfg["work_spec"])]
    selected=eligibility.individual_catalog_eligible
    all_chroms=sorted(eligibility.loc[selected,"chrom"].unique(),key=int)
    chr_list=chromosomes or (all_chroms if mode=="production" and stage=="gea" else cfg["pilot"]["chromosomes"])
    if mode=="production" and stage=="gea" and (chr_list!=all_chroms or envs!=cfg["environments"] or loci):
        raise ValueError("Production GEA uses the frozen complete autosomal scope and all 35 environments")
    if not set(chr_list)<=set(all_chroms) or len(set(chr_list))!=len(chr_list):
        raise ValueError("Invalid chromosome scope")
    if not set(envs)<=set(cfg["environments"]) or len(set(envs))!=len(envs):
        raise ValueError("Invalid environment scope")
    if full_chromosome and mode!="validation":
        raise ValueError("Full-chromosome engineering bench is validation only")
    if full_chromosome and (len(chr_list)>1 or len(envs)>1):
        raise ValueError("The full-chromosome benchmark permits one chromosome and one environment")
    if loci:
        if stage!="sensitivity":
            raise ValueError("Candidate ALT filters are enabled only for sensitivity")
        target_set=set(Path(loci).read_text().split())
        if not target_set or not target_set<=set(eligibility.locus):
            raise ValueError("Candidate ALT list contains unknown identifiers")
        selected &= eligibility.locus.isin(target_set)
    rng=np.random.default_rng(cfg["marker_seed"])
    limit=0 if (mode=="production" and stage=="gea") or full_chromosome or loci else (
            cfg["sensitivity"]["loci_per_chromosome"] if stage=="sensitivity" else cfg["pilot"]["loci_per_chromosome"])
    observed={c:engine.select_stratified(eligibility,(selected&eligibility.chrom.eq(c)).to_numpy(),limit,rng) for c in chr_list}
    return {c:v for c,v in observed.items() if len(v)},envs,spec


def marginal(out,cfg,mode,kind,charset,envset,eligibility,full_chromosome,loci,workers):
    observed,envs,spec=selection(cfg,mode,kind,charset,envset,eligibility,full_chromosome,loci)
    if not observed:
        raise ValueError("Empty task family")
    indices=np.concatenate(list(observed.values()))
    manifest={"chromosomes":list(observed),"environments":envs,"specs":[list(s) for s in spec],
              "registered_alt":len(indices),"jobs":len(envs)*len(observed),
              "family_order_sha256":__import__("hashlib").sha256(indices.astype("<i8").tobytes()).hexdigest(),
              "scope":"PRODUCTION_EXPLORATORY" if mode=="production" else "EXPLORATORY_"+mode.upper()}
    receipt=out/"tasks.json"
    if receipt.is_file() and json.loads(receipt.read_text())!=manifest:
        raise ValueError("Task scope changed; select a new stage directory")
    engine.atomic_json(manifest,receipt)
    engine.atomic_tsv(eligibility.iloc[indices],out/"family.tsv.gz")
    jobs=[(c,v,envs,spec,out) for c,v in observed.items()]
    failures=[]
    with ProcessPoolExecutor(max_workers=min(workers,len(jobs)),mp_context=multiprocessing.get_context("fork")) as pool:
        futures={pool.submit(run_chromosome,j):j[0] for j in jobs}
        for future in as_completed(futures):
            try:
                failures.extend(future.result())
            except Exception as exc:
                failures.append({"chromosome":futures[future],"error":repr(exc)})
    missing=[(c,e) for c in observed for e in envs if not valid_shard(out,c,e)]
    if failures or missing:
        engine.atomic_json({"failures":failures,"missing":missing},out/"incomplete.json")
        raise RuntimeError(f"{len(missing)} incomplete task(s); completed shards retained")
    hashes={f"{c}/{e}":engine.sha((out/c/f"{e}.tsv.gz").with_suffix(".json")) for c in observed for e in envs}
    engine.atomic_json({"receipt_sha256":hashes},out/"complete.json")
    (out/"incomplete.json").unlink(missing_ok=True)
