"""Checkpointed marginal GEA and fixed-climate validation for the expanded panel."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
import fcntl
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, qr, solve_triangular
from scipy.stats import chi2, false_discovery_control, rankdata, t

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"locus_inference"))
from scan import (MIN_BLOCKS, MIN_GROUPS, MIN_INDIVIDUALS, MIN_MAC, MIN_GROUP_RESIDUAL_DF,
                  covariance_tests, distances, estimates, fit, gram_latent, group_aggregation,
                  locus_patterns, structural_grams, zscore)
from lfmm_diagnostics import spatial_residual

SPECIFICATIONS=((5,20),(5,18),(5,22),(5,8),(5,10),(10,20),(5,0))
MODEL="group_spatial_GLS"
STATE={}


def log(message):
    print(f"[{datetime.now().astimezone().isoformat(timespec='seconds')}] {message}",flush=True)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def atomic_tsv(frame,path):
    temp=path.with_name(path.name+".partial")
    compression={"method":"gzip","mtime":0} if path.suffix==".gz" else None
    frame.to_csv(temp,sep="\t",index=False,compression=compression)
    temp.replace(path)


def atomic_json(item,path):
    temp=path.with_suffix(".partial")
    temp.write_text(json.dumps(item,indent=2)+"\n")
    temp.replace(path)


def host_fingerprint():
    return sha(Path("/etc/machine-id"))


def check_production(config, receipt, authorized):
    if not authorized or not receipt:
        raise ValueError("Production requires explicit authorization and a reviewed destination receipt")
    value=json.loads(receipt.read_text())
    if value.get("status")!="approved" or value.get("workflow_config_sha256")!=sha(config):
        raise ValueError("Production requires statistical approval of this exact workflow configuration")
    if value.get("destination_host_sha256")!=host_fingerprint():
        raise ValueError("Production destination does not match receipt")
    if value.get("development_host_sha256")==host_fingerprint() or not value.get("development_host_sha256"):
        raise ValueError("This release requires a separate production server")
    return value


def prepare_grams(dose,audit,markers,cache,fingerprint):
    receipt=cache/"gram.json"
    data=cache/"gram.npz"
    if receipt.is_file() and data.is_file():
        info=json.loads(receipt.read_text())
        if info["fingerprint"]!=fingerprint or sha(data)!=info["sha256"]:
            raise ValueError("Structural Gram cache differs from frozen inputs")
        with np.load(data) as f:
            return f["total"], {key:f[key] for key in f.files if key!="total"},info["marker_counts"]
    total,by_chrom,sizes=structural_grams(dose,audit,markers)
    temp=cache/"gram.partial.npz"
    np.savez(temp,total=total,**by_chrom)
    temp.replace(data)
    atomic_json({"fingerprint":fingerprint,"sha256":sha(data),"marker_counts":sizes},receipt)
    return total,by_chrom,sizes


def select_stratified(audit,eligible,limit,rng):
    indices=np.flatnonzero(eligible)
    if not limit or len(indices)<=limit:
        return indices
    frame=audit.iloc[indices].copy()
    frame["missing_bin"]=np.digitize(1-frame.n_called/len(STATE["meta"]),[1e-10,.025,.1,.25])
    frame["maf_bin"]=np.digitize(frame.mac/frame.allele_denominator,[.025,.10,.25])
    strata=[rng.permutation(rows.index.to_numpy()) for _,rows in frame.groupby(["missing_bin","maf_bin"])]
    selected=[]
    for level in range(max(map(len,strata))):
        for bucket in strata:
            if len(bucket)>level:
                selected.append(bucket[level])
            if len(selected)==limit:
                return np.sort(selected)
    raise RuntimeError("Incorrect sampling denominator")


def build_batches(dose,indices,onehot,groups,dist,audit):
    for loci,mask in locus_patterns(dose,indices):
        y=dose[np.ix_(loci,np.flatnonzero(mask))].T.astype(float)
        incidence=onehot[mask]
        local=np.flatnonzero(incidence.any(axis=0))
        if len(local)<MIN_GROUPS or groups.iloc[local].block.nunique()<MIN_BLOCKS:
            continue
        count=incidence.sum(0)
        use=np.flatnonzero(count>=3)
        avg=incidence[:,use].T/count[use,None]
        group_ok=len(use)>=MIN_GROUPS and groups.iloc[use].block.nunique()>=MIN_BLOCKS
        maf=(audit.mac/audit.allele_denominator).iloc[loci].to_numpy()
        d=dist[np.ix_(use,use)]
        base=.65*np.exp(-d/750)+.35*np.eye(len(use))+np.diag(18/count[use])
        group=[]
        if group_ok:
            response=avg@y
            index=np.digitize(maf,[.025,.10,.25])
            for j in np.unique(index):
                col=np.flatnonzero(index==j)
                f=(.0125,.0625,.175,.375)[j]
                L=cholesky((2*f*(1-f))*base+.025*np.eye(len(use)),lower=True)
                group.append((col,L,solve_triangular(L,response[:,col],lower=True),response[:,col]))
        yield loci,mask,y,local,incidence,avg,use,group


def fit_group(e, fixed, lower, y):
    X=np.column_stack((np.ones(len(e)),e,zscore(fixed)))
    rank=np.linalg.matrix_rank(X)
    dof=len(X)-rank
    if rank!=X.shape[1] or dof<MIN_GROUP_RESIDUAL_DF:
        return None
    wX=solve_triangular(lower,X,lower=True)
    _,coef,w,resid=fit(wX,y)
    se=np.sqrt((w[1]@w[1])*np.sum(resid**2,axis=0)/dof)
    good=se>1e-12
    pvalue=np.full_like(se,np.nan)
    pvalue[good]=2*t.sf(abs(coef[1,good]/se[good]),dof)
    return pvalue,coef[1],se,rank,dof,float(np.linalg.cond(wX)), X@coef


def result_rows(method,pc,k,loci,p,b,se,df,rank,n_ind,n_groups,blocks,condition,moran=np.nan,pc_resid=np.nan):
    se=np.asarray(se)
    keep=np.isfinite(p)&(se>0)
    return pd.DataFrame(dict(locus_index=loci[keep],method=method,pc=pc,k=k,p=p[keep],
                             beta=b[keep],se=se[keep],df=df,rank=rank,n_individuals=n_ind,
                             n_groups=n_groups,n_blocks=blocks,condition=condition,
                             residual_moran_I=np.broadcast_to(moran,len(p))[keep],
                             residual_abs_pc11_r=np.broadcast_to(pc_resid,len(p))[keep]))


def group_results(batches, exposure, nuisance, pc,k):
    results=[]
    s=STATE
    for loci,mask,_,_,_,avg,use,sets in batches:
        if not sets:
            continue
        env=avg@exposure[mask]
        fixed=avg@nuisance[mask]
        for col,lower,white,y in sets:
            result=fit_group(env,fixed,lower,white)
            if result is None:
                continue
            p,b,se,rank,df,condition,fitted=result
            residual=y-fitted
            external=s["group_external"][use]
            results.append(result_rows(MODEL,pc,k,loci[col],p,b,se,df,rank,int(np.any(avg>0,axis=0).sum()),len(use),
                s["groups"].iloc[use].block.nunique(),condition,
                spatial_residual(residual,s["dist"][np.ix_(use,use)]),
                np.abs(zscore(external)@zscore(residual)/(len(use)-1))))
    return results


def individual_results(batches,exposure,nuisance,pc=5,k=20):
    s=STATE
    results=[]
    for loci,mask,y,local,incidence,avg,use,sets in batches:
        d=np.column_stack((np.ones(mask.sum()),exposure[mask],zscore(nuisance[mask])))
        rank=np.linalg.matrix_rank(d)
        if rank!=d.shape[1]:
            continue
        n,b,w,err=fit(d,y)
        raw_df=len(d)-rank
        se=np.sqrt((w[1]@w[1])*np.sum(err**2,axis=0)/raw_df)
        p,_,_,_=estimates(b[1],se**2,raw_df)
        cluster=incidence[:,local].argmax(axis=1)
        measured=(len(y),len(local),s["groups"].iloc[local].block.nunique(),float(np.linalg.cond(d)))
        results.append(result_rows("LFMM2_derived_OLS",pc,k,loci,p,b[1],se,raw_df,rank,*measured))
        try:
            for method,p,b,ci,df in covariance_tests(d,y,cluster,s["kernel"],local,n_exposures=1):
                se=ci[0]/t.ppf(.975,df[0])
                results.append(result_rows(method,pc,k,loci,p[0],b[0],se,df[0],rank,*measured))
        except ValueError as exc:
            if str(exc)!="Cluster leverage prevents CR2 adjustment":
                raise
        if sets:
            gx=rankdata(avg@exposure[mask])
            bases=avg@s["explicit"][pc][mask]
            X=np.column_stack((np.ones(len(use)),zscore(rankdata(bases,axis=0))))
            rank=np.linalg.matrix_rank(X)+1
            df=len(use)-rank
            if rank!=X.shape[1]+1 or df<MIN_GROUP_RESIDUAL_DF:
                continue
            Q,_=qr(X,mode="economic")
            rx=gx-Q@(Q.T@gx)
            if np.linalg.norm(rx)<1e-8:
                continue
            for col,_,_,gy in sets:
                gy=rankdata(gy,axis=0)
                ry=gy-Q@(Q.T@gy)
                coef=(rx@ry)/(rx@rx)
                # The nominal t reference treats residual groups as independent.
                error=ry-rx[:,None]*coef
                se=np.sqrt(np.sum(error**2,axis=0)/(df*(rx@rx)))
                p,_,_,_=estimates(coef,se**2,df)
                results.append(result_rows("partial_rank_nominal",pc,0,loci[col],p,coef,se,df,rank,
                                          int(np.any(avg>0,axis=0).sum()),len(use),s["groups"].iloc[use].block.nunique(),np.linalg.cond(X)))
    return results


def prep_sim(dose,audit,rows,groups,avg,onehot,dist,ref,chrom,seed,reps):
    idx=np.flatnonzero(rows)
    complete=idx[audit.n_called.iloc[idx].to_numpy()==dose.shape[1]]
    incomplete=idx[audit.n_called.iloc[idx].to_numpy()<dose.shape[1]]
    rng=np.random.default_rng([seed,int(chrom)])
    n=min(96,len(complete),len(incomplete))
    if n<40:
        raise ValueError(f"Too few complete and incomplete ALT to simulate in chromosome {chrom}")
    complete=rng.choice(complete,n,replace=False)
    incomplete=rng.choice(incomplete,n,replace=False)
    y=avg@dose[complete].T
    X=np.column_stack((np.ones(len(groups)),zscore(avg@ref)))
    q,_=qr(X,mode="economic")
    residual=y-q@(q.T@y)
    ld=zscore(residual)
    scales=np.maximum(residual.std(axis=0,ddof=1),.06)
    called=onehot.T@np.isfinite(dose[incomplete].T)
    mask_fraction=1-called/onehot.sum(axis=0)[:,None]
    count=onehot.sum(axis=0)
    eye=np.eye(len(count))
    ranges=(250,750,1500)
    errors=[]
    active=[]
    for rep in range(reps):
        draw=np.random.default_rng([seed,int(chrom),rep,34343])
        r=ranges[rep%3]
        truth_cov=.55*np.exp(-dist/r)+.45*eye+np.diag(18/count)
        if (rep//3)%2:
            g=np.where(groups.lat>groups.lat.median(),1.20,.83)
            truth_cov*=np.outer(g,g)
        innovation=draw.normal(size=(len(groups),len(groups)))
        errors.append(cholesky(truth_cov,lower=True)@innovation@ld/np.sqrt(len(groups)))
        effect=np.zeros(n)
        col=draw.choice(n,max(6,int(n*.12)),replace=False)
        effect[col]=np.resize(np.array([.25,.50,.85]),len(col))*draw.choice([-1,1],len(col))
        active.append(effect)
    return dict(loci=complete,mask_donor=incomplete,errors=np.asarray(errors),fitted=q@(q.T@y),
                scale=scales,mask_frac=mask_fraction,active=np.asarray(active))


def simulation_projection(exposure,nuisance,sim,lower,mask_scales):
    X=np.column_stack((np.ones(len(exposure)),exposure,zscore(nuisance)))
    wX=solve_triangular(lower,X,lower=True)
    q,r=qr(wX,mode="economic")
    r_inv=solve_triangular(r,np.eye(len(r)))
    contrast=r_inv[1]@q.T
    df=len(q)-len(r)
    error=sim["errors"]*sim["scale"][None,None,:]
    shift=exposure[None,:,None]*sim["mask_frac"][None,:,:]
    masked_noise=error*mask_scales
    truth=sim["active"]*sim["scale"]
    base=sim["fitted"][None,:,:]
    out={}
    for case,noise,offset in (("complete",error,0),("mask_variance",masked_noise,0),
                             ("MNAR_moderate",masked_noise,.10*shift),("MNAR_stress",masked_noise,.75*shift)):
        null=base+noise+offset
        for signal,b in (("null",np.zeros_like(truth)),("mixed",truth)):
            responses=null+exposure[None,:,None]*b[:,None,:]
            batch=responses.transpose(1,0,2).reshape(len(exposure),-1)
            y=solve_triangular(lower,batch,lower=True)
            effect=contrast@y
            mse=np.maximum((y*y).sum(0)-((q.T@y)**2).sum(0),0)/df
            se=np.sqrt((contrast@contrast)*mse)
            p,beta,half,_=estimates(effect,se**2,df)
            shape=truth.shape
            out[case,signal]=(p.reshape(shape),beta.reshape(shape),half.reshape(shape),b,abs(sim["active"]))
    return out


def simulation_metrics(combined,reps):
    records=[]
    for (pc,k,mechanism,case),runs in combined.items():
        p,estimate,half,truth,size=[np.concatenate(v,axis=1) for v in zip(*runs)]
        tested=np.isfinite(p)
        p=np.where(tested,p,1.)
        significant=false_discovery_control(p,axis=1)<=.05
        active=truth!=0
        null=~active
        for i in range(reps):
            t_i=active[i]&tested[i]
            out={"pc":pc,"k":k,"rep":i,"mechanism":mechanism,"case":case,
                 "family_size":p.shape[1],"tested":int(tested[i].sum()),
                 "any_false":bool((significant[i]&null[i]).any()),
                 "fdp":int((significant[i]&null[i]).sum())/max(1,significant[i].sum()),
                 "null_p05":float((p[i,null[i]]<=.05).mean()),
                 "null_p001":float((p[i,null[i]]<=.001).mean()),
                 "coverage":float((abs(estimate[i,tested[i]]-truth[i,tested[i]])<=half[i,tested[i]]).mean()),
                 "signed_bias":float(np.mean((estimate[i,t_i]-truth[i,t_i])*np.sign(truth[i,t_i]))) if t_i.any() else np.nan,
                 "power":float(significant[i,active[i]].mean()) if active[i].any() else np.nan}
            for strength in (.25,.50,.85):
                s=active[i]&(size[i]==strength)
                out[f"power_{strength}"]=float(significant[i,s].mean()) if s.any() else np.nan
            records.append(out)
    return pd.DataFrame(records)


def worker(environment):
    s=STATE
    path=s["out"]/f"{environment}.tsv.gz"
    simpath=s["out"]/f"{environment}.simulation.tsv.gz"
    receipt=s["out"]/f"{environment}.json"
    if receipt.is_file():
        h=json.loads(receipt.read_text())
        files=[path,simpath] if s["reps"] else [path]
        if all(item.is_file() and h.get(item.name)==sha(item) for item in files):
            return
    observed=[]
    simulations={}
    env=zscore(s["env"][environment].to_numpy())
    gi=s["avg"]@env
    for chrom in s["chroms"]:
        solver=s["gram"]-s["grams"].get(chrom,0)
        latent={pc:gram_latent(solver,np.column_stack((env,s["explicit"][pc])),
                               max(k for p,k in s["specs"] if p==pc))[0]
                for pc in set(p for p,k in s["specs"])}
        batch=list(build_batches(s["dose"],s["observed"][chrom],s["onehot"],s["groups"],s["dist"],s["audit"]))
        if (5,20) in s["specs"]:
            observed.extend(individual_results(batch,env,np.column_stack((s["explicit"][5],latent[5][:,:20]))))
        for pc,k in s["specs"]:
            fixed=np.column_stack((s["explicit"][pc],latent[pc][:,:k]))
            observed.extend(group_results(batch,env,fixed,pc,k))
            if s["reps"]:
                sim=s["simulation"][chrom]
                fractions=sim["mask_frac"]
                for (m,case),output in simulation_projection(
                        gi,s["avg"]@fixed,sim,s["sim_lower"],np.sqrt(1+2*fractions)[None,:,:]).items():
                    simulations.setdefault((pc,k,m,case),[]).append(output)
    observed=pd.concat(observed,ignore_index=True)
    raw=observed[observed.method.eq("LFMM2_derived_OLS")].copy()
    if len(raw):
        lam=np.median((raw.beta/raw.se)**2)/chi2.ppf(.5,1)
        if np.isfinite(lam) and lam>0:
            raw["method"]="LFMM2_derived_GC"
            raw["p"]=chi2.sf((raw.beta/raw.se)**2/lam,1)
            raw["se"]*=np.sqrt(lam)
            raw["df"]=np.inf
            observed=pd.concat((observed,raw),ignore_index=True)
    observed["environment"]=environment
    observed=observed.merge(s["catalog"],left_on="locus_index",right_index=True,validate="m:1")
    atomic_tsv(observed,path)
    artifacts={path.name:sha(path)}
    if s["reps"]:
        trial=simulation_metrics(simulations,s["reps"])
        trial["environment"]=environment
        atomic_tsv(trial,simpath)
        artifacts[simpath.name]=sha(simpath)
    atomic_json(artifacts,receipt)
    log(f"{environment} complete; {len(observed)} observed validation rows")


def configure(args,config):
    strata={"pilot":"PILOT_EXPLORATORY","validation":"DIAGNOSTIC_EXPLORATORY","production":"PRODUCTION"}
    efile=args.environment/"groups.tsv"
    definitions=args.environment/"variables.tsv"
    env_receipt=json.loads((args.environment/"manifest.json").read_text())
    for file in (efile,definitions):
        if env_receipt["sha256"][file.name]!=sha(file):
            raise ValueError(f"Environment manifest hash mismatch: {file.name}")
    panel=json.loads((args.calls/"complete.json").read_text())
    if panel["panel_sha256"]!=config["panel_sha256"] or env_receipt["version"]!=config["environment_version"]:
        raise ValueError("Environment or genotype provenance differs")
    manifest={"config":sha(args.config),"inputs":{x.name:sha(x) for x in
              (efile,definitions,args.individual,args.group_pc,args.markers,args.calls/"allele_audit.tsv.gz",
               args.calls/"dosage.npy",args.calls/"missingness_by_sample.tsv")},
              "mode":args.mode,"scope":strata[args.mode],"source":{x.name:sha(x) for x in
              (Path(__file__),ROOT/"locus_inference/scan.py",ROOT/"spatial_inference/methods.py",
               ROOT/"parameter_selection/lfmm_diagnostics.py")},
              "production":args.mode=="production"}
    meta=pd.read_csv(args.individual,sep="\t",index_col="id")
    sample=pd.read_csv(args.calls/"missingness_by_sample.tsv",sep="\t",usecols=["sample","group"])
    groups=pd.read_csv(efile,sep="\t",index_col="group")
    group_pc=pd.read_csv(args.group_pc,sep="\t",index_col="id").loc[groups.index]
    category=pd.read_csv(definitions,sep="\t").set_index("environment")
    if (not np.array_equal(meta.index,sample["sample"]) or not np.array_equal(meta.group,sample.group)
            or len(meta)!=env_receipt["individuals"] or len(groups)!=env_receipt["groups"]
            or not groups[["lon","lat","block"]].loc[meta.group].reset_index(drop=True).equals(
                meta[["lon","lat","block"]].reset_index(drop=True))):
        raise ValueError("Frozen individual and expanded group design differ")
    if (not np.isfinite(groups[category.index]).all().all()
            or not np.isfinite(meta[["lon","lat",*(f"PC{i}" for i in range(1,11))]]).all().all()):
        raise ValueError("Missing or nonnumeric exposure or structure")
    return manifest,meta,groups,group_pc,category


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("config","environment","calls","individual","group-pc","markers","out"):
        parser.add_argument(f"--{key}",type=Path,required=True)
    parser.add_argument("--mode",choices=("pilot","validation","production"),default="pilot")
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--receipt",type=Path)
    parser.add_argument("--authorize-production",action="store_true")
    parser.add_argument("--dry-run",action="store_true")
    args=parser.parse_args()
    config=json.loads(args.config.read_text())
    if args.mode=="production":
        approval=check_production(args.config,args.receipt,args.authorize_production)
        if not config.get("production_ready") or approval.get("engine")!="multi_environment_v3":
            raise ValueError("Expanded formal statistical configuration has not been released")
    manifest,meta,groups,group_pc,category=configure(args,config)
    if args.mode=="production" and approval.get("input_sha256")!=manifest["inputs"]:
        raise ValueError("Approved production input hashes do not match")
    if args.dry_run:
        print(json.dumps(manifest,indent=2))
        return
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/"run.lock").open("w") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        execute(args,config,manifest,meta,groups,group_pc,category)


def execute(args,config,manifest,meta,groups,group_pc,category):
    receipt=args.out/"run.json"
    if receipt.exists() and json.loads(receipt.read_text())!=manifest:
        raise ValueError("Checkpoint configuration or input changed; select a new output directory")
    atomic_json(manifest,receipt)
    avg,onehot=group_aggregation(meta,groups)
    expected=groups.n_samples.to_numpy()
    if not np.array_equal(onehot.sum(0),expected):
        raise ValueError("Expanded group counts disagree with genotype sample registry")
    dist=distances(groups)
    audit=pd.read_csv(args.calls/"allele_audit.tsv.gz",sep="\t",dtype={"chrom":str})
    dose=np.load(args.calls/"dosage.npy",mmap_mode="r")
    if dose.shape!=(len(audit),len(meta)) or audit.locus.duplicated().any():
        raise ValueError("ALT order or dosage dimensions invalid")
    marker=pd.read_csv(args.markers,sep="\t",usecols=["marker"]).marker
    autosomes=audit.chrom.str.fullmatch(r"[1-9][0-9]*")
    eligible=autosomes&audit.variable&audit.mac.ge(MIN_MAC)&audit.n_called.ge(MIN_INDIVIDUALS)&audit.haploid_calls.eq(0)
    chroms=sorted(audit.loc[eligible,"chrom"].unique(),key=int) if args.mode=="production" else config["pilot_chromosomes"]
    if len(set(chroms))!=len(chroms) or any(not re.fullmatch(r"[1-9][0-9]*",c) for c in chroms):
        raise ValueError("Chromosomes must be distinct autosomal identifiers")
    env=groups.loc[meta.group,category.index].reset_index(drop=True)
    cache_keys={k:manifest["inputs"][k] for k in (args.markers.name,"dosage.npy","allele_audit.tsv.gz")}
    cache_keys["solver_source_sha256"]=manifest["source"]["scan.py"]
    gram,grams,sizes=prepare_grams(dose,audit,marker,args.out,cache_keys)
    pcs={k:meta[[f"PC{i}" for i in range(1,k+1)]+["lon","lat"]].to_numpy() for k in (5,10)}
    reps=config["validation_replicates"] if args.mode=="validation" else 0
    specs=([tuple(config["work_spec"])] if args.mode=="production" else SPECIFICATIONS)
    if tuple(config["work_spec"])!=(5,20):
        raise ValueError("This release defines PC5/K20 as its work specification")
    STATE.update(meta=meta,env=env,groups=groups,group_external=group_pc.PC11.to_numpy(),onehot=onehot,
                 avg=avg,dist=dist,kernel=.95*np.exp(-dist/500)+.05*np.eye(len(groups)),catalog=audit[
                     ["locus","chrom","position","mac","n_called","original_missing_fraction"]],
                 audit=audit,dose=dose,gram=gram,grams=grams,explicit=pcs,
                 specs=specs,chroms=chroms,out=args.out,reps=reps)
    limit=0 if args.mode=="production" else config["pilot_alt_per_chromosome"]
    rng=np.random.default_rng(config["marker_seed"])
    STATE["observed"]={c:select_stratified(audit,(eligible&audit.chrom.eq(c)).to_numpy(),limit,rng) for c in chroms}
    chosen=np.concatenate(list(STATE["observed"].values()))
    atomic_tsv(audit.iloc[chosen],args.out/"observed_family.tsv.gz")
    if reps:
        STATE["simulation"]={c:prep_sim(dose,audit,(eligible&audit.chrom.eq(c)&~audit.locus.isin(marker)&
                                              ~audit.index.isin(chosen)).to_numpy(),
                         groups,avg,onehot,dist,pcs[10],c,config["simulation_seed"],reps) for c in chroms}
        STATE["sim_lower"]=cholesky(.65*np.exp(-dist/750)+.35*np.eye(len(groups))+np.diag(18/expected),lower=True)
        atomic_tsv(pd.concat([pd.DataFrame({"complete_alt":audit.locus.iloc[d["loci"]].to_numpy(),
                               "mask_alt":audit.locus.iloc[d["mask_donor"]].to_numpy(),"chrom":c})
                               for c,d in STATE["simulation"].items()]),args.out/"simulation_family.tsv.gz")
    atomic_json(dict(environments=len(category),groups=len(groups),individuals=len(meta),
                     markers=sum(sizes.values()),observed_alt=len(chosen),reps=reps,
                     chromosomes=chroms,simulation_alt=sum(len(d["loci"]) for d in STATE.get("simulation",{}).values())),
                args.out/"denominators.json")
    log(f"Prepared {len(category)} environment tasks")
    with ProcessPoolExecutor(max_workers=min(len(category),args.workers),mp_context=multiprocessing.get_context("fork")) as pool:
        list(pool.map(worker,category.index))
    atomic_json({"environment_tasks":len(category),"production":args.mode=="production",
                 "results":{name:sha(args.out/f"{name}.json") for name in category.index}},
                args.out/"complete.json")
    log("All environment shards verified and complete")


if __name__=="__main__":
    main()
