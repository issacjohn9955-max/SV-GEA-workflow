"""Cross-fitted LFMM2 structure and locus-specific spatial inference diagnostics."""
import argparse
import gzip
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.linalg import cholesky
from scipy.stats import false_discovery_control, t

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/"parameter_selection"),str(ROOT/"spatial_inference")]
from lfmm_diagnostics import distances, gram_latent, group_aggregation, zscore
from methods import cr2_weights, design_matrix, estimates, fit, gls_test

STATE = {}
ENV = ["bio3","bio15","bio18","wind","srad"]
MIN_INDIVIDUALS = 120
MIN_GROUPS = 30
MIN_BLOCKS = 12
MIN_MAC = 10
MIN_GROUP_RESIDUAL_DF = 20
METHODS = ("LFMM2_CR2","LFMM2_spatial_500","group_spatial_GLS")


def structural_grams(dose, audit, marker_index):
    lookup=set(marker_index)
    good=audit.locus.isin(lookup)&audit.legacy_status.eq("included")&audit.mac.ge(20)&audit.haploid_calls.eq(0)
    grams={}
    sizes={}
    for chrom, ix in audit[good].groupby("chrom").groups.items():
        y=dose[np.asarray(ix)].astype(float).T
        y-=y.mean(axis=0)
        grams[chrom]=y@y.T
        sizes[chrom]=len(ix)
    if len(grams)<20 or min(sum(sizes.values())-v for v in sizes.values()) < 500:
        raise ValueError("Too few independent structural markers")
    gram=sum(grams.values())
    return gram,grams,sizes


def covariance_tests(design,y,clusters,kernel,retained_groups,n_exposures=5):
    q, beta, influence, residual = fit(design,y)
    exposure=slice(1,1+n_exposures)
    adjusted=cr2_weights(q,influence[exposure],clusters)
    score=np.stack([adjusted[:,i,clusters==i]@residual[clusters==i]
                    for i in range(len(retained_groups))],axis=1)
    projected=adjusted@q
    moment=-(projected@projected.transpose(0,2,1))
    diag=np.arange(len(retained_groups))
    moment[:,diag,diag]+=np.sum(adjusted**2,axis=2)
    for model, k in (("LFMM2_CR2",None),("LFMM2_spatial_500",kernel[np.ix_(retained_groups,retained_groups)])):
        if k is None:
            variance=np.sum(score**2,axis=1)
            vk=moment
        else:
            variance=np.sum(score*(k@score),axis=1)
            vk=k@moment
        df=np.trace(vk,axis1=1,axis2=2)**2/np.einsum("ijk,ikj->i",vk,vk)
        p,b,half,_=estimates(beta[exposure],variance,df[:,None])
        yield model,p,b,half,df


def group_batch(y, values, incidence, min_called, group_meta, dist, nuisance, maf):
    counts=incidence.sum(axis=0)
    use=counts>=min_called
    loc=dist[np.ix_(use,use)]
    blocks=group_meta.block.to_numpy()[use]
    if use.sum()<MIN_GROUPS or len(np.unique(blocks))<MIN_BLOCKS:
        return None,"insufficient_groups_or_blocks"
    weights=(incidence[:,use]/counts[use]).T
    gy=weights@y
    # The tested panel here permits only diploid calls. Dose mean is exactly
    # 2 * called ALT alleles / called alleles, with no denominator imputation.
    fixed=weights@nuisance
    env=weights@values
    design=design_matrix(np.column_stack((env,fixed)))
    rank=np.linalg.matrix_rank(design)
    if rank!=design.shape[1] or len(design)-rank<MIN_GROUP_RESIDUAL_DF:
        return None,"rank_or_group_df"
    cov=.65*np.exp(-loc/750)+.35*np.eye(use.sum())+np.diag(18/counts[use])
    covariances=[(2*f*(1-f))*cov+.025*np.eye(use.sum()) for f in (.0125,.0625,.175,.375)]
    p,b,half,df=gls_test(env,fixed,gy,covariances,np.digitize(maf,[.025,.10,.25]))
    return (p,b,half,df,rank,int(use.sum()),len(np.unique(blocks))),"eligible"


def locus_patterns(dose, indices):
    valid=np.isfinite(dose[indices])
    masks=np.packbits(valid,axis=1)
    _, inverse=np.unique(masks,axis=0,return_inverse=True)
    order=np.argsort(inverse,kind="stable")
    for chunk in np.split(order,np.flatnonzero(np.diff(inverse[order]))+1):
        yield indices[chunk],valid[chunk[0]]


def worker(chrom):
    s=STATE
    result=s["out"]/f"scan_{chrom}.npz"
    table=s["out"]/f"eligibility_{chrom}.tsv.gz"
    if result.exists() and table.exists():
        return
    audit=s["audit"]
    rows=np.flatnonzero(audit.chrom.to_numpy()==chrom)
    details=audit.iloc[rows].copy()
    columns=["n_environments","n_blocks","rank_individual","rank_group","gls_groups","gls_blocks"]
    for col in columns:
        details[col]=0
    basic=np.full(len(rows),"eligible",dtype="<U80")
    basic[~details.variable.to_numpy()]="no_observed_dosage_variation"
    basic[(basic=="eligible")&(details.mac.to_numpy()<MIN_MAC)]="low_MAC"
    basic[(basic=="eligible")&(details.n_called.to_numpy()<MIN_INDIVIDUALS)]="few_individuals"
    basic[(basic=="eligible")&(details.haploid_calls.to_numpy()>0)]="unverified_mixed_or_haploid"
    if chrom in ("Z","W"):
        basic[basic=="eligible"]="sex_chromosome_validation_pending"
    nmethods=3
    p=np.full((len(rows),nmethods,5),np.nan)
    beta,half,dfs=[np.full_like(p,np.nan) for _ in range(3)]
    reasons_ind=basic.copy()
    reasons_group=basic.copy()
    candidates=rows[basic=="eligible"]
    # Report coverage even for loci that fail the genetic eligibility gate.
    for loci,mask in locus_patterns(s["dose"],rows):
        represented=s["onehot"][mask].any(axis=0)
        ix=loci-rows[0]
        details.loc[loci,"n_environments"]=int(represented.sum())
        details.loc[loci,"n_blocks"]=s["group"].loc[represented,"block"].nunique()
    if len(candidates):
        train=s["gram"]-s["grams"].get(chrom,0)
        latent,_,_=gram_latent(train,np.column_stack((s["env"],s["fixed"])),s["k"])
        closed,_,_=gram_latent(train,s["fixed"],s["k"])
        conditional=np.column_stack((s["env"],s["fixed"],latent[:,:s["k"]]))
        group_nuisance=np.column_stack((s["fixed"],closed[:,:s["k"]]))
        for loci,mask in locus_patterns(s["dose"],candidates):
            ix=loci-rows[0]
            incidence=s["onehot"][mask]
            represented=np.flatnonzero(incidence.any(axis=0))
            blocks=s["group"].iloc[represented].block.nunique()
            if len(represented)<MIN_GROUPS or blocks<MIN_BLOCKS:
                reasons_ind[ix]=reasons_group[ix]="insufficient_groups_or_blocks"
                continue
            y=s["dose"][np.ix_(loci,np.flatnonzero(mask))].T.astype(float)
            design=np.column_stack((np.ones(mask.sum()),conditional[mask,:5],zscore(conditional[mask,5:])))
            rank=np.linalg.matrix_rank(design)
            details.loc[loci,"rank_individual"]=rank
            if rank==design.shape[1] and len(y)>rank:
                clusters=incidence[:,represented].argmax(axis=1)
                try:
                    for m,(_,pv,b,h,df) in enumerate(covariance_tests(design,y,clusters,s["kernel"],represented)):
                        p[ix,m],beta[ix,m],half[ix,m],dfs[ix,m]=pv.T,b.T,h.T,df
                except ValueError as exc:
                    if str(exc)!="Cluster leverage prevents CR2 adjustment":
                        raise
                    reasons_ind[ix]="cluster_leverage"
            else:
                reasons_ind[ix]="rank_or_individual_df"
            maf=details.loc[loci,"mac"].to_numpy()/details.loc[loci,"allele_denominator"].to_numpy()
            response,reason=group_batch(y,s["env"][mask],incidence,3,s["group"],s["dist"],group_nuisance[mask],maf)
            reasons_group[ix]=reason
            if response is not None:
                pv,b,h,df,rank,ng,nb=response
                p[ix,2],beta[ix,2],half[ix,2],dfs[ix,2]=pv.T,b.T,h.T,df
                details.loc[loci,["rank_group","gls_groups","gls_blocks"]]=[rank,ng,nb]
    reasons_ind[(reasons_ind=="eligible")&~np.isfinite(p[:,0]).all(axis=1)]="degenerate_covariance"
    reasons_group[(reasons_group=="eligible")&~np.isfinite(p[:,2]).all(axis=1)]="degenerate_covariance"
    spatial_status=reasons_ind.copy()
    spatial_status[(spatial_status=="eligible")&~np.isfinite(p[:,1]).all(axis=1)]="degenerate_spatial_covariance"
    details["individual_status"]=reasons_ind
    details["individual_spatial_status"]=spatial_status
    details["group_gls_status"]=reasons_group
    temp=result.with_name(f"{result.stem}.partial.npz")
    np.savez_compressed(temp,p=p,beta=beta,half_ci=half,df=dfs,loci=details.locus.to_numpy(dtype=str))
    path=table.with_name(table.name+".partial")
    details.to_csv(path,sep="\t",index=False,compression="gzip")
    path.replace(table)
    temp.replace(result)
    print(f"scan {chrom}: {len(candidates)} candidates, {np.isfinite(p[:,2,0]).sum()} GLS",flush=True)


def finalize(stages, source, target, calls, meta):
    """Export the full per-environment test family from chromosome receipts."""
    eligibility, blocks = [], {key: [] for key in ("p","beta","half_ci","df")}
    for chrom in stages:
        table = pd.read_csv(source/f"eligibility_{chrom}.tsv.gz",sep="\t",dtype={"chrom":str})
        with np.load(source/f"scan_{chrom}.npz") as stage:
            if not np.array_equal(table.locus.to_numpy(),stage["loci"]):
                raise ValueError(f"Checkpoint ALT order differs for chromosome {chrom}")
            for key in blocks:
                values=stage[key]
                if values.shape != (len(table),len(METHODS),len(ENV)):
                    raise ValueError(f"Checkpoint {key} has wrong dimensions for chromosome {chrom}")
                blocks[key].append(values)
        eligibility.append(table)
    combined = pd.concat(eligibility,ignore_index=True)
    panel = json.loads((calls/"complete.json").read_text())
    audit = pd.read_csv(calls/"allele_audit.tsv.gz",sep="\t",usecols=["locus"])
    if not np.array_equal(combined.locus.to_numpy(),audit.locus.to_numpy()):
        raise ValueError("Checkpoint ALT order differs from the frozen-call audit")
    ploidy = np.load(calls/"ploidy.npy",mmap_mode="r")
    if ploidy.shape != (len(combined),len(meta)) or len(meta)!=panel["n_individuals"]:
        raise ValueError("Call matrix and individual design dimensions differ")
    source_order = pd.read_csv(calls/"missingness_by_sample.tsv",sep="\t",
                               usecols=["sample","group"],dtype=str)
    if (source_order["sample"].tolist()!=meta.index.astype(str).tolist() or
            source_order["group"].tolist()!=meta["group"].astype(str).tolist()):
        raise ValueError("Individual design sample order or group assignment differs from the call audit")
    groups = meta.groupby("group").indices
    if len(groups)!=panel["n_groups"]:
        raise ValueError("Individual design grouping differs from the frozen-call audit")
    used_n = np.zeros(len(combined),dtype=int)
    used_an = np.zeros_like(used_n)
    used_groups = np.zeros_like(used_n)
    for rows in groups.values():
        local = ploidy[:,rows]
        n = np.count_nonzero(local,axis=1)
        eligible = n>=3
        used_n += np.where(eligible,n,0)
        used_an += np.where(eligible,local.sum(axis=1),0).astype(int)
        used_groups += eligible
    gls = combined.group_gls_status.eq("eligible").to_numpy()
    if not np.array_equal(used_groups[gls],combined.loc[gls,"gls_groups"].to_numpy()):
        raise ValueError("Group support differs from the fitted GLS checkpoints")
    combined["gls_called_individuals"] = np.where(gls,used_n,0)
    combined["gls_called_alleles"] = np.where(gls,used_an,0)
    write_associations(combined, {key:np.concatenate(value) for key,value in blocks.items()}, target)
    temporary = target/"eligibility.partial.tsv.gz"
    combined.to_csv(temporary,sep="\t",index=False,compression="gzip")
    temporary.replace(target/"eligibility.tsv.gz")
    complete = dict(total=len(combined),legacy=int(combined.legacy_status.eq("included").sum()),
                    cr2_eligible=int(combined.individual_status.eq("eligible").sum()),
                    gls_eligible=int(gls.sum()),panel_sha256=panel["panel_sha256"],production=False)
    receipt = target/"complete.partial.json"
    receipt.write_text(json.dumps(complete,indent=2)+"\n")
    receipt.replace(target/"complete.json")


def write_associations(eligibility, arrays, target):
    path = target/"association_diagnostics.partial.tsv.gz"
    with gzip.open(path,"wt") as handle:
        for m,name in enumerate(METHODS):
            group_model = name == "group_spatial_GLS"
            count = eligibility["gls_called_individuals"] if group_model else eligibility["n_called"]
            groups = eligibility["gls_groups"] if group_model else eligibility["n_environments"]
            for i,env in enumerate(ENV):
                p,b,half,df = (arrays[key][:,m,i] for key in ("p","beta","half_ci","df"))
                tested = np.isfinite(p)
                se,statistic,q = (np.full(len(p),np.nan) for _ in range(3))
                if tested.any():
                    if np.any(~np.isfinite(df[tested]) | (df[tested]<=0) |
                              ~np.isfinite(half[tested]) | (half[tested]<=0)):
                        raise ValueError(f"Invalid fitted intervals for {name}/{env}")
                    se[tested] = half[tested]/t.ppf(.975,df[tested])
                    statistic[tested] = b[tested]/se[tested]
                    np.testing.assert_allclose(2*t.sf(abs(statistic[tested]),df[tested]),p[tested],
                                               rtol=1e-9,atol=1e-300)
                    q[tested] = false_discovery_control(p[tested])
                frame = pd.DataFrame(dict(locus=eligibility.locus,method=name,environment=env,p=p,
                                          q_exploratory=q,beta=b,std_error=se,statistic=statistic,df=df,
                                          ci_lower=b-half,ci_upper=b+half,called_individuals=count.where(tested),
                                          environment_groups=groups.where(tested),family_tested=int(tested.sum())))
                frame.to_csv(handle,sep="\t",index=False,header=(m==0 and i==0))
    path.replace(target/"association_diagnostics.tsv.gz")


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--calls",type=Path,required=True)
    ap.add_argument("--legacy",type=Path,required=True)
    ap.add_argument("--pca-markers",type=Path)
    ap.add_argument("--out","--output",type=Path,required=True)
    ap.add_argument("--from-checkpoints",type=Path,
                    help="Export an already completed scan without re-estimating structure or associations")
    ap.add_argument("--pc",type=int,choices=(5,10),default=5)
    ap.add_argument("--k",type=int,choices=(18,20,22),default=20)
    ap.add_argument("--workers",type=int,default=16)
    a=ap.parse_args(argv)
    if not a.from_checkpoints and not a.pca_markers:
        ap.error("--pca-markers is required when fitting a new diagnostic scan")
    a.out.mkdir(parents=True,exist_ok=True)
    meta=pd.read_csv(a.legacy/"individual_design.tsv",sep="\t",index_col="id")
    if a.from_checkpoints:
        if a.from_checkpoints.resolve() == a.out.resolve():
            ap.error("Use a separate --output directory when exporting existing checkpoints")
        if not (a.from_checkpoints/"complete.json").is_file():
            ap.error("The source diagnostic scan has no completion receipt")
        settings=json.loads((a.from_checkpoints/"settings.json").read_text())
        if settings.get("production") is not False:
            ap.error("Only diagnostic checkpoints may be exported")
        (a.out/"settings.json").write_text(json.dumps(settings,indent=2)+"\n")
        finalize(settings["chromosomes"],a.from_checkpoints,a.out,a.calls,meta)
        return
    dose=np.load(a.calls/"dosage.npy",mmap_mode="r")
    audit=pd.read_csv(a.calls/"allele_audit.tsv.gz",sep="\t",dtype={"chrom":str})
    group=pd.read_csv(a.legacy/"group_design.tsv",sep="\t",index_col="id")
    _,onehot=group_aggregation(meta,group)
    dist=distances(group)
    marker_idx=pd.read_csv(a.pca_markers,sep="\t",usecols=["marker"]).marker
    gram,grams,sizes=structural_grams(dose,audit,marker_idx)
    fixed=meta[[f"PC{i}" for i in range(1,a.pc+1)]+["lon","lat"]].to_numpy()
    stages=audit.chrom.unique()
    receipt=a.out/"settings.json"
    settings=dict(pc=a.pc,diagnostic_k=a.k,structure_markers=sizes,chromosomes=stages.tolist(),production=False)
    if receipt.exists() and json.loads(receipt.read_text()) != settings:
        raise ValueError("Run settings changed")
    receipt.write_text(json.dumps(settings,indent=2)+"\n")
    STATE.update(audit=audit,dose=dose,env=zscore(meta[ENV].to_numpy()),fixed=fixed,group=group,onehot=onehot,
                 gram=gram,grams=grams,dist=dist,kernel=.95*np.exp(-dist/500)+.05*np.eye(len(dist)),
                 out=a.out,k=a.k)
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=multiprocessing.get_context("fork")) as pool:
        list(pool.map(worker,stages))
    finalize(stages,a.out,a.out,a.calls,meta)


if __name__=="__main__":
    main()
