"""Run sensitivity and prediction branches against a completed SV GEA run."""
import argparse
from datetime import datetime
import fcntl
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
from partial_rank import partial_rank
from workflow import digest, json_write, products


def read(path, **options):
    return pd.read_csv(path, sep='\t', **options)


def write(frame, path):
    frame.to_csv(path, sep='\t', index=False)


def log(message):
    print(f'[{datetime.now().astimezone().isoformat(timespec="seconds")}] {message}', flush=True)


def paired(run, pc, k, env, base, options, out):
    for variable in env:
        def load(folder):
            table = read(folder/'associations.tsv.gz', usecols=['locus','environment','beta','q'])
            return table[table.environment.eq(variable)].drop(columns='environment')
        single = load(base/f'lfmm_pc{pc}_k{k}_{variable}')
        frames = []
        for dimension in options:
            folder = run/f'lfmm_pc{pc}' if dimension == k else base/f'lfmm_pc{pc}_k{dimension}_joint'
            g = load(folder).rename(columns={'beta':'joint_beta','q':'joint_q'})
            if set(single.locus) != set(g.locus):
                raise ValueError('The LFMM dosages must have identical allele sets.')
            g = g.merge(single.rename(columns={'beta':'single_beta','q':'single_q'}), on='locus', validate='one_to_one')
            frames.append(g.assign(environment=variable, pc_count=pc, joint_k=dimension, single_k=k,
                                   same_direction=np.sign(g.joint_beta)==np.sign(g.single_beta)))
        write(pd.concat(frames), out/f'{variable}.tsv.gz')


def sensitivity(run, pc, cfg, out):
    prep = run/'prepared'
    design = read(prep/'group_design.tsv',index_col='id')
    freq = read(prep/'group_frequency_all.tsv.gz',index_col='id')
    if not freq.index.equals(design.index):
        raise ValueError('Group order differs in the prepared inputs.')
    env = cfg['environments']
    x = design[env].to_numpy(float)
    y = freq.to_numpy(float)
    pcs = [f'PC{i}' for i in range(1,pc+1)]
    primary = pcs+(['lon','lat'] if cfg['adjust_geography'] else [])
    marker = read(prep/'marker_catalog.tsv.gz',dtype={'chrom':str})
    chrom = marker.set_index('locus').reindex(freq.columns).get('chrom')
    models = {'unadjusted':([],np.ones(y.shape[1],bool))}
    if primary != pcs:
        models['pc_only'] = (pcs,np.ones(y.shape[1],bool))
    if chrom is not None:
        autosomal = chrom.str.removeprefix('chr').isin([str(i) for i in range(1,39)]).to_numpy()
        if autosomal.any():
            models['autosomes_test_family'] = (primary,autosomal)
    rows = []
    for name,(cov,keep) in models.items():
        rho,p,n,detail = partial_rank(y[:,keep],x,design[cov].to_numpy(float),return_diagnostics=True)
        for j,e in enumerate(env):
            good = np.isfinite(p[:,j])
            q = np.full(len(good),np.nan)
            if good.any():
                q[good] = false_discovery_control(p[good,j])
            rows.append(pd.DataFrame({'model':name,'environment':e,'locus':freq.columns[keep],
                                     'rho':rho[:,j],'p':p[:,j],'q':q,'n_groups':n,
                                     'status':detail['reason'][:,j]}))
    write(pd.concat(rows),out/'partial_sensitivity.tsv.gz')
    p = read(run/f'partial_pc{pc}'/'associations.tsv.gz',usecols=['locus','environment','rho','q'])
    p = p.rename(columns={'q':'rank_q'}).dropna(subset=['rank_q'])
    candidates = p[p.rank_q < cfg['alpha']].sort_values('rank_q').groupby('environment').head(10)
    refs = []
    for locus,e in candidates[['locus','environment']].itertuples(index=False,name=None):
        for i,group in enumerate(design.index):
            keep = np.arange(len(design))!=i
            rho,pv,n = partial_rank(freq[[locus]].to_numpy()[keep],design[[e]].to_numpy()[keep],
                                    design[primary].to_numpy()[keep])
            refs.append((locus,e,group,rho.item(),pv.item(),n.item()))
    write(pd.DataFrame(refs,columns=['locus','environment','omitted_group','rho','nominal_p','n_groups']),
          out/'leave_one_group.tsv')
    rda = read(run/f'rda_pc{pc}'/'locus_loadings.tsv.gz',usecols=['locus','max_abs_loading_z'])
    rank = p.rename(columns={'rho':'rank_rho'})
    lf = read(run/f'lfmm_pc{pc}'/'associations.tsv.gz',usecols=['locus','environment','beta','q'])
    lf = lf.rename(columns={'beta':'lfmm_beta','q':'lfmm_q'})
    eligible = rda.max_abs_loading_z.notna().any()
    write(pd.DataFrame([(z,eligible,int((rda.max_abs_loading_z>z).sum())) for z in (3,3.5,4,cfg['loading_z'])],
                       columns=['loading_z','gate_open','exploratory_loci']).drop_duplicates(),out/'rda_thresholds.tsv')
    d=rank.merge(lf,on=['locus','environment'],how='outer',validate='one_to_one')
    d=d.merge(rda,on='locus',how='left',validate='many_to_one')
    a,b = d.rank_q < cfg['alpha'], d.lfmm_q < cfg['alpha']
    c = d.max_abs_loading_z > cfg['loading_z']
    d['same_direction'] = np.sign(d.rank_rho)==np.sign(d.lfmm_beta)
    d['all_three'] = a & b & c & d.same_direction
    write(d[a|b|c],out/'candidate_evidence.tsv')
    d=d.assign(partial_tested=d.rank_q.notna(),lfmm_tested=d.lfmm_q.notna(),both_tested=d.rank_q.notna()&d.lfmm_q.notna())
    write(d.groupby('environment',as_index=False)[['partial_tested','lfmm_tested','both_tested','all_three']].sum(),
          out/'evidence_counts.tsv')


def forest(run, cfg, out):
    prep = run/'prepared'
    sites = read(prep/'group_design.tsv',index_col='id')
    freq = read(prep/'group_frequency_all.tsv.gz',index_col='id')
    if not freq.index.equals(sites.index):
        raise ValueError('Group order differs in the prepared inputs.')
    units = sites.block.to_numpy() if cfg['ml']['outer_unit']=='block' else sites.index.to_numpy()
    targets = cfg['environments']
    y = sites[targets].to_numpy(float)
    lon = np.deg2rad(sites.lon)
    geo = np.column_stack([np.sin(lon),np.cos(lon),sites.lat])
    sv = freq.to_numpy(float)
    stems = ['geography','sv','geography_sv']
    options = [(leaf, features) for leaf in (2,5) for features in (0.5,1.0)]
    rows = []

    def inputs(tr, te):
        block = sv[tr]
        counts = np.isfinite(block).sum(axis=0)
        mean = np.divide(np.nansum(block,axis=0),counts,out=np.zeros(len(counts)),where=counts>0)
        z = np.nan_to_num(block-mean)
        var = np.divide((z*z).sum(axis=0),counts,out=np.zeros(len(counts)),where=counts>0)
        possible = np.flatnonzero((counts>=np.ceil(cfg['ml']['min_train_group_fraction']*len(tr)))&(var>1e-12))
        keep = possible[np.argsort(-var[possible],kind='stable')[:min(200,cfg['ml']['marker_cap'])]]
        if not len(keep):
            raise ValueError('No variable, callable SV features for forest training fold.')
        a = np.where(np.isfinite(block[:,keep]),block[:,keep],mean[keep])
        b = sv[np.ix_(te,keep)]
        b = np.where(np.isfinite(b),b,mean[keep])
        return [(geo[tr],geo[te]),(a,b),(np.column_stack([geo[tr],a]),np.column_stack([geo[te],b]))]

    def predict(a,b,tr,option):
        leaf, features = option
        center = y[tr].mean(axis=0)
        scale = y[tr].std(axis=0)
        scale = np.where(scale>0,scale,1)
        model = RandomForestRegressor(n_estimators=32,min_samples_leaf=leaf,max_features=features,
                                     random_state=cfg['seed'],n_jobs=1)
        return model.fit(a,(y[tr]-center)/scale).predict(b).reshape(len(b),len(targets))*scale+center

    for tr,te in LeaveOneGroupOut().split(y,groups=units):
        score = np.zeros((len(stems),len(options)))
        inner = min(3,len(set(units[tr])))
        for ai,bi in GroupKFold(inner).split(tr,groups=units[tr]):
            a,b = tr[ai],tr[bi]
            train_scale = np.where(y[a].std(axis=0)>0,y[a].std(axis=0),1)
            for m,(left,right) in enumerate(inputs(a,b)):
                for j,option in enumerate(options):
                    score[m,j] += (abs(y[b]-predict(left,right,a,option))/train_scale).sum()
        for m,(left,right) in enumerate(inputs(tr,te)):
            option = options[score[m].argmin()]
            prediction = predict(left,right,tr,option)
            for i, idx in enumerate(te):
                for j, env in enumerate(targets):
                    rows.append((sites.index[idx],units[idx],env,stems[m],y[idx,j],prediction[i,j],*option))
    columns = ['group','holdout','environment','model','truth','prediction','min_leaf','max_features']
    pred = pd.DataFrame(rows,columns=columns)
    if len(pred)!=len(sites)*len(targets)*len(stems) or pred.duplicated(columns[:1]+columns[2:4]).any():
        raise ValueError('Invalid prediction coverage.')
    write(pred,out/'predictions.tsv')
    residual = pred.truth-pred.prediction
    metrics = pred.assign(ae=abs(residual),se=residual**2).groupby(['environment','model'],as_index=False).agg(
        n_groups=('group','size'),mae=('ae','mean'),mse=('se','mean'))
    write(metrics.assign(rmse=np.sqrt(metrics.mse)).drop(columns='mse'),out/'metrics.tsv')


def execute(run,out,pc,ks,with_forest):
    if json.loads((run/'progress.json').read_text())['status']!='complete':
        raise ValueError('Complete the parent workflow first.')
    cfg = json.loads((run/'prepared/settings.json').read_text())
    k = cfg['lfmm_k']
    env = cfg['environments']
    tasks = []
    r = os.environ.get('SV_RSCRIPT','Rscript')
    for dimension,target in [(x,'') for x in ks if x!=k]+[(k,e) for e in env]:
        name = f'lfmm_pc{pc}_k{dimension}_{target or "joint"}'
        tasks.append((name,lambda dest,dim=dimension,e=target: subprocess.run(
            [r,str(ROOT/'scripts/models.R'),'lfmm',str(pc),str(run/'prepared'),str(dim),e,str(dest)],check=True)))
    tasks += [('lfmm_paired',lambda dest: paired(run,pc,k,env,out,sorted(set(ks+[k])),dest)),
              ('association_sensitivity',lambda dest: sensitivity(run,pc,cfg,dest))]
    if with_forest:
        tasks.append(('random_forest',lambda dest: forest(run,cfg,dest)))
    parent = [run/name/'checkpoint.json' for name in ('prepared',f'lfmm_pc{pc}',f'partial_pc{pc}',f'rda_pc{pc}')]
    for marker in parent:
        if json.loads(marker.read_text())['files']!=products(marker.parent):
            raise ValueError(f'Parent checkpoint mismatch: {marker.parent.name}')
    identity = {'pc':pc,'k':ks,'forest':with_forest,
                'parent':{m.parent.name:digest(m) for m in parent},
                'code':{p.name:digest(p) for p in [Path(__file__),ROOT/'scripts/models.R',ROOT/'scripts/partial_rank.py']}}
    receipt = out/'fingerprint.json'
    if receipt.exists() and json.loads(receipt.read_text())!=identity:
        raise ValueError('Use a new extension output directory for changed inputs.')
    json_write(receipt,identity)
    done = []
    for name,task in tasks:
        path = out/name
        marker = path/'checkpoint.json'
        progress = {'stage':name,'completed':done,'total':len(tasks)}
        json_write(out/'progress.json',dict(progress,status='running'))
        try:
            if marker.is_file() and json.loads(marker.read_text())==products(path):
                log(f'REUSE {name}')
            else:
                log(f'START {name}')
                with TemporaryDirectory(dir=out,prefix=f'.{name}.') as tmp:
                    build=Path(tmp)/'products'
                    build.mkdir()
                    task(build)
                    json_write(build/'checkpoint.json',products(build))
                    if path.exists():
                        shutil.rmtree(path)
                    build.rename(path)
                log(f'DONE {name}')
        except Exception:
            json_write(out/'progress.json',dict(progress,status='failed'))
            raise
        done.append(name)
    json_write(out/'progress.json',{'status':'complete','stage':None,'completed':done,'total':len(tasks)})


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('run',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--pc',type=int,choices=(3,5,10),default=3)
    p.add_argument('--k',type=int,nargs='+',default=[3,5,10])
    p.add_argument('--forest',action='store_true')
    args=p.parse_args()
    if min(args.k)<1:
        p.error('K must be positive.')
    args.output.mkdir(parents=True,exist_ok=True)
    with (args.output/'extension.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        execute(args.run.resolve(),args.output.resolve(),args.pc,sorted(set(args.k)),args.forest)
