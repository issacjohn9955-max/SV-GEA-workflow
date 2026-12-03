"""Combine verified environment shards, adjust defined families and summarize PC/K evidence."""
import argparse
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2, false_discovery_control, norm, t

sys.path.insert(0,str(Path(__file__).resolve().parent))
from run import MODEL, atomic_json, atomic_tsv, sha


def adjust(p,total,method="bh"):
    """BH/BY over the registered family, treating uncomputed tests as P=1."""
    if total<len(p) or not np.isfinite(p).all() or ((p<0)|(p>1)).any():
        raise ValueError("Inconsistent multiplicity family")
    if not len(p):
        return np.array([],dtype=float)
    if method=="bh":
        ratio=total/len(p)
        return np.minimum(1,ratio*false_discovery_control(p))
    harmonic=np.sum(1/np.arange(1,total+1,dtype=float))
    return np.minimum(1,harmonic*adjust(p,total))


def holm(values,total):
    if total<len(values):
        raise ValueError("Holm family smaller than tested set")
    order=np.argsort(values,kind="stable")
    result=np.empty_like(values,dtype=float)
    result[order]=np.minimum(1,np.maximum.accumulate(values[order]*(total-np.arange(len(values)))))
    return result


def adjust_families(frame, env, total):
    frame["q_environment_BH"]=np.nan
    frame["q_all_BH"]=np.nan
    frame["q_all_BY"]=np.nan
    frame["p_hierarchy_Holm"]=np.nan
    frame["category_bonferroni"]=np.nan
    frame["category"]=frame.environment.map(env)
    for _,part in frame.groupby(["method","pc","k"],sort=False):
        p=part.p.to_numpy()
        universe=total*len(env)
        frame.loc[part.index,"q_all_BH"]=adjust(p,universe)
        frame.loc[part.index,"q_all_BY"]=adjust(p,universe,"by")
        for _,e in part.groupby("environment",sort=False):
            frame.loc[e.index,"q_environment_BH"]=adjust(e.p.to_numpy(),total)
        n_cat=env.nunique()
        # Bonferroni category intersection and equal-alpha allocation across
        # categories. Inside an opened category use Holm to control familywise error.
        for name,sub in part.groupby("category",sort=False):
            category_total=total*int(env.eq(name).sum())
            raw=sub.p.to_numpy()
            cat_gate=min(1,float(np.min(raw))*category_total*n_cat)
            frame.loc[sub.index,"category_bonferroni"]=cat_gate
            frame.loc[sub.index,"p_hierarchy_Holm"]=np.maximum(cat_gate,np.minimum(1,
                n_cat*holm(raw,category_total)))
    frame["family_environment"]=total
    frame["family_all"]=total*len(env)
    return frame


def statistics(frame):
    rows=[]
    qq=[]
    for key,g in frame.groupby(["environment","method","pc","k"],sort=False):
        g=g.sort_values("p")
        p=g.p.to_numpy()
        name,method,pc,k=key
        rows.append(dict(environment=name,method=method,pc=pc,k=k,n_tested=len(g),
            median_df=g.df.replace(np.inf,np.nan).median(),median_rank=g["rank"].median(),
            median_condition=g.condition.median(),median_moran_I=g.residual_moran_I.median(),
            median_abs_pc11_r=g.residual_abs_pc11_r.median(),min_groups=g.n_groups.min(),
            median_groups=g.n_groups.median(),min_blocks=g.n_blocks.min(),
            lambda_p=np.median(chi2.isf(np.maximum(p,1e-300),1))/chi2.ppf(.5,1),
            prop_p05=np.mean(p<.05),prop_p001=np.mean(p<.001)))
        expected=(np.arange(len(p))+.5)/len(p)
        subset=np.unique(np.r_[np.arange(min(12,len(p))),np.linspace(0,len(p)-1,min(100,len(p)),dtype=int)])
        qq.append(pd.DataFrame(dict(environment=name,method=method,pc=pc,k=k,
            expected_p=expected[subset],observed_p=np.maximum(p[subset],1e-300))))
    return pd.DataFrame(rows),pd.concat(qq,ignore_index=True)


def simulation_summary(data):
    keys=["environment","pc","k","mechanism","case"]
    measures=["fdp","any_false","null_p05","null_p001","coverage","signed_bias","power",
              "power_0.25","power_0.5","power_0.85"]
    gb=data.groupby(keys,sort=False)
    summary=gb[measures].mean().join(gb[measures].sem().add_suffix("_mcse")).join(
        gb[["family_size","tested"]].first()).join(gb.size().rename("replicates")).reset_index()
    n=summary.replicates
    p=summary.any_false
    crit=norm.ppf(.975)
    radius=crit*np.sqrt(p*(1-p)/n+crit**2/(4*n*n))
    center=p+crit**2/(2*n)
    denominator=1+crit**2/n
    summary["any_false_wilson_lo"]=(center-radius)/denominator
    summary["any_false_wilson_hi"]=(center+radius)/denominator
    return summary


def compare_effects(glm):
    main=glm[glm.pc.eq(5)&glm.k.eq(20)][["environment","locus","beta","original_missing_fraction"]]
    rows=[]
    for (pc,k),part in glm.groupby(["pc","k"]):
        compare=main.merge(part[["environment","locus","beta"]],on=["environment","locus"],suffixes=("_work","_alternate"),
                           validate="1:1")
        compare["stratum"]=np.where(compare.original_missing_fraction<=1e-10,"original_complete",
                                   np.where(compare.original_missing_fraction<=.10,"original_missing_le10pct","original_missing_gt10pct"))
        for env,g in compare.groupby("environment"):
            for stratum,h in [("all",g),*g.groupby("stratum",sort=False)]:
                x=h.beta_work.to_numpy()
                y=h.beta_alternate.to_numpy()
                rows.append(dict(environment=env,pc=pc,k=k,stratum=stratum,matched=len(h),
                    beta_r=np.corrcoef(x,y)[0,1] if len(h)>1 and x.std()>0 and y.std()>0 else np.nan,
                    median_abs_beta_difference=np.median(abs(x-y)),
                    same_direction=np.mean(np.sign(x)==np.sign(y))))
    return pd.DataFrame(rows)


def recommendations(sim,obs,effects,qc):
    null=sim.query("mechanism == 'complete' and case == 'null'").set_index(["environment","pc","k"])
    mixed=sim.query("mechanism == 'complete' and case == 'mixed'").set_index(["environment","pc","k"])
    mild=sim.query("mechanism == 'MNAR_moderate' and case == 'mixed'").set_index(["environment","pc","k"])
    stress=sim.query("mechanism == 'MNAR_stress' and case == 'mixed'").set_index(["environment","pc","k"])
    group=obs[obs.method.eq(MODEL)].set_index(["environment","pc","k"])
    ec=effects[effects.stratum.eq("all")].set_index(["environment","pc","k"])
    quality=qc.set_index("environment")
    rows=[]
    for (environment,pc,k),m in mixed.iterrows():
        n=null.loc[environment,pc,k]
        obs_row=group.loc[environment,pc,k]
        vif=quality.loc[environment,f"vif_pc{pc}_geography"]
        ordinal=ec.loc[environment,pc,k]
        alternative=bool(vif<=10 and n.null_p05<=.075 and m.fdp<=.075 and
                         m.fdp+1.96*m.fdp_mcse<=.10 and m.coverage>=.90 and
                         m["power_0.85"]>=.15 and abs(obs_row.median_moran_I)<=.20)
        neighbors=np.nan
        if pc==5 and k==20:
            neighbors=min(ec.loc[environment,5,18].beta_r,ec.loc[environment,5,22].beta_r)
        rows.append(dict(environment=environment,pc=pc,k=k,group_testable=obs_row.n_tested,
            complete_null_any_false=n.any_false,complete_null_wilson_lo=n.any_false_wilson_lo,
            complete_null_wilson_hi=n.any_false_wilson_hi,nominal_null_p05=n.null_p05,
            complete_mixed_fdr=m.fdp,complete_mixed_fdr_mcse=m.fdp_mcse,
            complete_coverage=m.coverage,strong_power=m["power_0.85"],vif=vif,
            residual_moran_I=obs_row.median_moran_I,residual_pc11_r=obs_row.median_abs_pc11_r,
            median_rank=obs_row.median_rank,median_df=obs_row.median_df,condition=obs_row.median_condition,
            mnar_moderate_fdr=mild.loc[environment,pc,k].fdp,
            mnar_stress_fdr=stress.loc[environment,pc,k].fdp,
            beta_r_vs_work=ordinal.beta_r,beta_r_nearby_min=neighbors,
            provisional_calibration_pass=alternative))
    results=pd.DataFrame(rows)
    results["supports_pc5_k20_work"]=results.provisional_calibration_pass&results.pc.eq(5)&results.k.eq(20)&results.beta_r_nearby_min.ge(.9)
    decisions=[]
    for name,d in results.groupby("environment",sort=False):
        working=d.query("pc == 5 and k == 20").iloc[0]
        viable=d[d.provisional_calibration_pass]
        status="supports_work_spec" if working.supports_pc5_k20_work else (
            "additional_sensitivity" if len(viable) else "no_reliable_screened_spec")
        alternatives=viable.sort_values(["strong_power","complete_mixed_fdr"],ascending=[False,True])
        ordered=[f"PC{int(x.pc)}/K{int(x.k)}" for x in alternatives.itertuples()
                 if (x.pc,x.k)!=(5,20)]
        decisions.append(dict(environment=name,work_pc=5,work_k=20,status=status,
            alternatives=",".join(ordered),supported_options=len(viable),vif=working.vif,
            nominal_null_p05=working.nominal_null_p05,mixed_fdr=working.complete_mixed_fdr,
            complete_null_any_false=working.complete_null_any_false,coverage=working.complete_coverage,
            strong_power=working.strong_power,mnar_moderate_fdr=working.mnar_moderate_fdr,
            mnar_stress_fdr=working.mnar_stress_fdr,
            beta_r_near=working.beta_r_nearby_min,residual_moran_I=working.residual_moran_I,
            formal_acceptance="not_evaluated_at_full_production_family"))
    return results,pd.DataFrame(decisions)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("run","environment","out"):
        p.add_argument(f"--{key}",type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    cfg=json.loads((a.run/"run.json").read_text())
    finished=json.loads((a.run/"complete.json").read_text())
    denom=json.loads((a.run/"denominators.json").read_text())
    definition=pd.read_csv(a.environment/"variables.tsv",sep="\t").set_index("environment")
    catalog=pd.read_csv(a.run/"observed_family.tsv.gz",sep="\t",dtype={"chrom":str})
    if len(catalog)!=denom["observed_alt"] or catalog.locus.duplicated().any():
        raise ValueError("Observed family receipt differs from ALT universe")
    observations,simulation=[],[]
    for name in definition.index:
        receipt=a.run/f"{name}.json"
        if finished["results"].get(name)!=sha(receipt):
            raise ValueError(f"Checkpoint receipt has changed for {name}")
        for file,expected in json.loads(receipt.read_text()).items():
            if sha(a.run/file)!=expected:
                raise ValueError(f"Checkpoint input has changed: {file}")
        records=pd.read_csv(a.run/f"{name}.tsv.gz",sep="\t",dtype={"chrom":str})
        if not records.environment.eq(name).all() or not records.locus.isin(catalog.locus).all():
            raise ValueError("Association rows outside registered universe")
        observations.append(records)
        if denom["reps"]:
            simulation.append(pd.read_csv(a.run/f"{name}.simulation.tsv.gz",sep="\t",keep_default_na=False,na_values=[""]))
    frame=pd.concat(observations,ignore_index=True)
    if frame.duplicated(["environment","method","pc","k","locus"]).any():
        raise ValueError("Duplicate registered association")
    frame=adjust_families(frame,definition.category,len(catalog))
    frame["scope"]=cfg["scope"]
    frame["inference_status"]=np.where(cfg["production"]&frame.method.eq(MODEL),
                                       "production_model_reviewed","exploratory_not_calibrated")
    critical=t.ppf(.975,frame.df.to_numpy())
    frame["ci95_lo"]=frame.beta-critical*frame.se
    frame["ci95_hi"]=frame.beta+critical*frame.se
    atomic_tsv(frame,a.out/"associations.tsv.gz")
    summary,qq=statistics(frame)
    atomic_tsv(summary,a.out/"observed_diagnostics.tsv")
    atomic_tsv(qq,a.out/"qq_points.tsv.gz")
    gls=frame[frame.method.eq(MODEL)]
    main=gls.query("pc == 5 and k == 20").copy()
    focal=main[main.p.le(.001)].copy()
    focal["evidence_level"]="1_exploratory"
    focal["independent_evidence"]="none"
    focal["missing_risk"]=np.where(focal.original_missing_fraction>.10,"high_review_priority","unresolved")
    focal["alt_environment_cluster"]=focal.locus+"|"+focal.environment.map(definition.correlation_cluster).astype(str)
    atomic_tsv(focal,a.out/"exploratory_candidates.tsv")
    if simulation:
        trials=pd.concat(simulation,ignore_index=True)
        sim=simulation_summary(trials)
        stability=compare_effects(gls)
        qc=pd.read_csv(a.environment/"environment_qc.tsv",sep="\t")
        diagnostics,decision=recommendations(sim,summary,stability,qc)
        for data,name in ((trials,"simulation_replicates.tsv.gz"),(sim,"simulation_summary.tsv.gz"),
                          (stability,"effect_stability.tsv.gz"),(diagnostics,"pc_k_diagnostics.tsv"),
                          (decision,"environment_decisions.tsv")):
            atomic_tsv(data,a.out/name)
        atomic_json({"working_pc":5,"working_k":20,"counts":decision.status.value_counts().to_dict(),
                     "sim_alt":denom["simulation_alt"],"replicates":denom["reps"],
                     "formal_production_ready":False},a.out/"working_decision.json")
    products={x.name:sha(x) for x in a.out.iterdir() if x.is_file() and x.name!="manifest.json"}
    atomic_json({"scope":cfg["scope"],"production":cfg["production"],"uncomputed_coverage_policy":"implicit p=1",
                 "observed_family_alt":len(catalog),"cross_environment_total":len(catalog)*len(definition),
                 "methods_are_separate_families":True,"outputs_sha256":products},a.out/"manifest.json")


if __name__=="__main__":
    main()
