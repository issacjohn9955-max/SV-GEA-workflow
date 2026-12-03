"""Nine-factor conditional GLS and blocked partial RDA on complete group matrices."""
import subprocess

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular

from release_common import ROOT, engine
from marginal import STATE


def standardized(x):
    return engine.zscore(x)


def condition_stats(x,z):
    one=np.ones((len(x),1))
    reduced=np.hstack((one,standardized(z)))
    design=np.hstack((reduced,standardized(x)))
    rank=np.linalg.matrix_rank(design)
    inverse=np.linalg.pinv(np.corrcoef(design[:,1:],rowvar=False))
    return {"groups":len(x),"rank":int(rank),"parameters":design.shape[1],
            "residual_df":int(len(x)-rank),"condition":float(np.linalg.cond(design)),
            "env_vif":inverse.diagonal()[-x.shape[1]:].tolist()}


def analyze(cfg,args,out,env,eligible):
    s=STATE
    names=cfg["conditional_environments"]
    pc,k=cfg["work_spec"]
    X=standardized(s["env"][names].to_numpy())
    base=s["explicit"][pc]
    GX=s["avg"]@X
    GF=s["avg"]@base
    design=condition_stats(GX,GF)
    if design["rank"]!=design["parameters"] or design["residual_df"]<cfg["eligibility"]["min_group_residual_df"]:
        raise ValueError("Nine-factor group design is rank deficient or has inadequate residual df")
    chromosomes=args.chromosomes or cfg["pilot"]["chromosomes"]
    if len(set(chromosomes))!=len(chromosomes) or not set(chromosomes)<=set(s["grams"]):
        raise ValueError("Invalid conditional chromosome scope")
    designs=[]
    rows=[]
    rda=[]
    rng=np.random.default_rng(cfg["marker_seed"])
    for chrom in chromosomes:
        selected=(eligible.group_catalog_eligible&eligible.chrom.eq(chrom)).to_numpy()
        limit=0 if args.mode=="production" else cfg["pilot"]["loci_per_chromosome"]
        ix=engine.select_stratified(eligible,selected,limit,rng)
        if not len(ix):
            continue
        latent=engine.gram_latent(s["gram"]-s["grams"][chrom],np.column_stack((X,base)),k)[0][:,:k]
        nuisance=np.column_stack((base,latent))
        diag=condition_stats(GX,s["avg"]@nuisance)
        diag["chromosome"]=chrom
        designs.append(diag)
        if diag["rank"]!=diag["parameters"]:
            continue
        for loci,mask,_,_,_,avg,use,sets in engine.build_batches(
                s["dose"],ix,s["onehot"],env,s["dist"],s["audit"]):
            if not sets:
                continue
            cov=avg@nuisance[mask]
            exp=avg@X[mask]
            matrix=np.column_stack((np.ones(len(use)),exp,standardized(cov)))
            rank=np.linalg.matrix_rank(matrix)
            df=len(use)-rank
            if rank!=matrix.shape[1] or df<cfg["eligibility"]["min_group_residual_df"]:
                continue
            for cols,lower,y,raw in sets:
                if len(use)==len(env):
                    rda.extend(zip(loci[cols],raw.T))
                w=solve_triangular(lower,matrix,lower=True)
                _,beta,influence,error=engine.fit(w,y)
                variance=(influence[1:10]**2).sum(1)[:,None]*(error**2).sum(0)/df
                p,_,half,_=engine.estimates(beta[1:10],variance,df)
                for j,name in enumerate(names):
                    rows.append(pd.DataFrame(dict(locus=eligible.locus.to_numpy()[loci[cols]],environment=name,
                        beta=beta[j+1],p=p[j],ci95_lo=beta[j+1]-half[j],ci95_hi=beta[j+1]+half[j],
                        df=df,n_groups=len(use),rank=rank,chromosome=chrom,pc=pc,k=k,
                        inference_status="conditional_exploratory")))
    rda=[(idx,y) for idx,y in rda if np.ptp(y)>0]
    if not rows or len(rda)<10:
        raise ValueError("Insufficient estimable conditional results or complete RDA responses")
    conditional=pd.concat(rows,ignore_index=True).dropna(subset=["p"])
    conditional["q_joint_family_BH"]=engine.false_discovery_control(conditional.p.to_numpy())
    engine.atomic_tsv(conditional,out/"conditional_gls.tsv.gz")
    rng=np.random.default_rng(cfg["marker_seed"]+2)
    size=min(cfg["conditional"]["rda_alt_cap"],len(rda))
    use=sorted(rng.choice(len(rda),size,replace=False))
    group_matrix=pd.DataFrame(np.stack([rda[i][1] for i in use],axis=1),
        columns=eligible.locus.to_numpy()[[rda[i][0] for i in use]])
    Xout=pd.DataFrame(np.column_stack((GX,GF)),columns=names+["PC"+str(i+1) for i in range(pc)]+cfg["geography"])
    Xout.insert(0,"block",env.block.to_numpy())
    Xout.insert(0,"group",env.index)
    engine.atomic_tsv(Xout,out/"rda_design.tsv")
    engine.atomic_tsv(group_matrix,out/"rda_response.tsv.gz")
    engine.atomic_json({"conditional_design":design,"chromosome_design":designs,"complete_rda_candidates":len(rda),
                        "rda_alt_retained":size,"conditional_tests":len(conditional)},
                       out/"design_diagnostics.json")
    subprocess.run([args.rscript,str(ROOT/"release_workflow/rda.R"),str(out),
                   ",".join(names),",".join(Xout.columns[2+len(names):]),
                   str(cfg["conditional"]["permutations"]),str(cfg["marker_seed"])],check=True)
    outputs=("conditional_gls.tsv.gz","design_diagnostics.json","rda_global.tsv","rda_axes.tsv",
             "rda_environment_arrows.tsv","rda_site_scores.tsv")
    engine.atomic_json({"scope":"conditional_exploratory","sha256":{x:engine.sha(out/x) for x in outputs}},
                       out/"complete.json")
