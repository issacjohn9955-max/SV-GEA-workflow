"""Align a frozen cohort, compute one SV PCA and prepare method-specific matrices."""
import argparse
from datetime import datetime
from functools import lru_cache
import gzip
import json
from math import factorial, prod
from pathlib import Path
import re
import subprocess

import numpy as np
import pandas as pd

from design_diagnostics import diagnose, write_diagnostics
from panel_contract import verify_lock

PCS = [3, 5, 10]
MARKER_BATCH = 2048
GZIP_TABLE = {'method': 'gzip', 'compresslevel': 1, 'mtime': 0}


def log(message):
    print(f'[{datetime.now().astimezone().isoformat(timespec="seconds")}] {message}', flush=True)


def load_config(path):
    config = json.loads(path.read_text())
    for key in ('genotype', 'samples', 'groups'):
        config[key] = path.parent / config[key]
    if config['kind'] not in ('observed', 'synthetic'):
        raise ValueError('kind must be observed or synthetic.')
    if config['genotype_format'] not in ('dosage_tsv', 'vcf_bcf'):
        raise ValueError('genotype_format must be dosage_tsv or vcf_bcf.')
    if config.get('lfmm_solver', 'lea') not in ('lea', 'gram'):
        raise ValueError('lfmm_solver must be lea or gram.')
    variables = config['environments']
    if not variables or len(set(variables)) != len(variables) or any(
        re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', v) is None or
        v.lower() in {'group','sample','lon','lat','block','y','true','false','na','inf','nan',
                      'if','else','repeat','while','function','for','in','next','break','null'} or
        re.fullmatch(r'PC[0-9]+',v,re.I) for v in variables
    ):
        raise ValueError('Use distinct simple non-reserved environment column names.')
    for name, minimum in [('lfmm_k',1),('permutations',19),('min_called_per_group',1),('seed',1)]:
        if type(config[name]) is not int or config[name]<minimum:
            raise ValueError(f'{name} must be an integer >= {minimum}.')
    for key in ('adjust_geography','rda_blocked'):
        if not isinstance(config[key],bool):
            raise ValueError(f'{key} must be a JSON boolean.')
    for key in ('alpha','loading_z'):
        if not np.isfinite(config[key]) or config[key]<=0:
            raise ValueError(f'{key} must be positive and finite.')
    if config['alpha']>=1:
        raise ValueError('alpha must be less than one.')
    ml = config['ml']
    if (ml['outer_unit'] not in ('block','site') or
        not 0 < ml['min_train_group_fraction'] <= 1 or
        type(ml['inner_folds']) is not int or ml['inner_folds'] < 2 or
        type(ml['marker_cap']) is not int or ml['marker_cap'] < 1 or
        not ml['alphas'] or not all(np.isfinite(a) and a > 0 for a in ml['alphas'])):
        raise ValueError('Invalid nested ML settings.')
    verify_lock(config, path)
    return config


def read_ids(path, columns):
    tab = pd.read_csv(path, sep='\t', dtype={'sample':str,'group':str,'block':str})
    if not set(columns)<=set(tab.columns) or tab.empty:
        raise ValueError(f'Missing required columns or rows in {path.name}.')
    tab = tab[columns]
    if tab.isna().any().any():
        raise ValueError(f'Missing required values in {path.name}.')
    for name in set(columns)&{'sample','group','block'}:
        if not tab[name].map(lambda x: bool(x.strip()) and x==x.strip() and '\n' not in x).all():
            raise ValueError(f'Invalid ID in {path.name}: {name}.')
    return tab


def dosage_table(path, ids):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as stream:
        header = stream.readline().rstrip('\r\n').split('\t')
    if header[0]!='sample' or len(set(header))!=len(header) or any(not x.strip() for x in header):
        raise ValueError('Dosage TSV needs a sample column and unique, nonempty marker IDs.')
    frame = pd.read_csv(path,sep='\t',dtype={'sample':str})
    if frame['sample'].duplicated().any() or not set(ids)<=set(frame['sample']):
        raise ValueError('Dosage table has duplicated IDs or omits a requested sample.')
    dose = frame.set_index('sample').loc[ids].to_numpy(dtype=np.float32)
    observed = dose[~np.isnan(dose)]
    if not np.isin(observed,[0,1,2]).all():
        raise ValueError('Dosage TSV accepts only observed diploid integers 0/1/2 or NA.')
    return dose, None, pd.DataFrame({'locus':header[1:]})


@lru_cache(maxsize=4096)
def decode_gt(call, n_alts):
    parts = re.split(r'[/|]', call)
    if '.' in parts:
        return (0, *([np.nan] * n_alts))
    alleles = tuple(map(int, parts))
    if not 1 <= len(alleles) <= 2 or not all(0 <= a <= n_alts for a in alleles):
        raise ValueError('unsupported called GT')
    return (len(alleles), *(2 * alleles.count(a) / len(alleles) for a in range(1, n_alts + 1)))


def query_bcf(path, ids, executable):
    samples = subprocess.check_output([executable,'query','-l',str(path)],text=True).splitlines()
    if len(set(samples))!=len(samples) or not set(ids)<=set(samples):
        raise ValueError('BCF sample IDs are duplicated or a requested sample is absent.')
    positions = {sample: i for i, sample in enumerate(samples)}
    idx = None if samples == ids else [positions[s] for s in ids]
    dosage, ploidy, catalog = [], [], []
    dose_batch = np.empty((MARKER_BATCH, len(ids)), dtype=np.float32)
    ploidy_batch = np.empty_like(dose_batch, dtype=np.uint8)
    used = 0
    query = [executable,'query','-f',r'%CHROM\t%POS\t%END\t%ID\t%REF\t%ALT[\t%GT]\n',str(path)]
    with subprocess.Popen(query,stdout=subprocess.PIPE,text=True) as proc:
        try:
            for number,line in enumerate(proc.stdout,1):
                chrom,pos,end,record,ref,alt,*gt = line.rstrip('\n').split('\t')
                if len(gt)!=len(samples):
                    raise ValueError(f'GT column count differs at record {number}.')
                if alt == '.':
                    continue
                alts = alt.split(',')
                selected = gt if idx is None else [gt[i] for i in idx]
                codes = {call: i for i, call in enumerate(set(selected))}
                try:
                    lookup = np.asarray([decode_gt(call, len(alts)) for call in codes], dtype=np.float32)
                except ValueError as exc:
                    raise ValueError(f'Unsupported called GT at record {number}.') from exc
                decoded = lookup[np.fromiter((codes[call] for call in selected),
                                             dtype=np.intp, count=len(ids))].T
                for j,alt_seq in enumerate(alts,1):
                    catalog.append((f'SV{number:09d}_A{j}',chrom,pos,end,record,ref,alt_seq,j))
                    dose_batch[used] = decoded[j]
                    ploidy_batch[used] = decoded[0]
                    used += 1
                    if used == MARKER_BATCH:
                        dosage.append(dose_batch.copy())
                        ploidy.append(ploidy_batch.copy())
                        used = 0
        except BaseException:
            proc.kill()
            raise
        if proc.wait()!=0:
            raise RuntimeError('bcftools query failed.')
    if used:
        dosage.append(dose_batch[:used].copy())
        ploidy.append(ploidy_batch[:used].copy())
    if not catalog:
        raise ValueError('No ALT allele columns found.')
    markers=pd.DataFrame(catalog,columns=['locus','chrom','position','end','record_id','ref','alt','alt_index'])
    return np.concatenate(dosage).T, np.concatenate(ploidy).T, markers


def pca(dose):
    n,m=dose.shape
    gram=np.zeros((n,n))
    valid_marker=np.zeros(m,dtype=bool)
    for start in range(0,m,MARKER_BATCH):
        block=dose[:,start:start+MARKER_BATCH].astype(float, order='C')
        counts=np.isfinite(block).sum(axis=0)
        means=np.divide(np.nansum(block,axis=0),counts,out=np.zeros(block.shape[1]),where=counts>0)
        block-=means
        block=np.nan_to_num(block,nan=0.0)
        variance=np.divide((block*block).sum(axis=0),counts,out=np.zeros(len(counts)),where=counts>0)
        keep=(counts>=2)&(variance>1e-12)
        valid_marker[start:start+len(keep)]=keep
        z=block[:,keep]/np.sqrt(variance[keep])
        gram+=z@z.T
    if valid_marker.sum()<10:
        raise ValueError('Fewer than 10 variable markers are available for PCA.')
    values,vectors=np.linalg.eigh(gram/valid_marker.sum())
    values=np.maximum(values[::-1],0)
    if len(values)<11 or values[9]<=values[0]*1e-10:
        raise ValueError('The genotype matrix supplies fewer than 10 estimable PCs.')
    pcs=vectors[:,::-1][:,:10]*np.sqrt(values[:10])
    for j in range(10):
        if pcs[np.abs(pcs[:,j]).argmax(),j]<0:
            pcs[:,j]*=-1
    return pcs,values,valid_marker


def write_matrix(values, rows, columns, path):
    compression = GZIP_TABLE if path.suffix == '.gz' else None
    pd.DataFrame(values,index=rows,columns=columns).to_csv(
        path,sep='\t',index=True,index_label='id',compression=compression)


def make_group_frequencies(dose, ploidy, sample_groups, groups, min_called):
    freqs=np.full((len(groups),dose.shape[1]),np.nan)
    for row,label in enumerate(groups):
        mask=sample_groups==label
        d=dose[mask]
        valid=np.isfinite(d)
        called=valid.sum(axis=0)
        n=np.where(valid,2 if ploidy is None else ploidy[mask],0)
        denominator=n.sum(axis=0)
        numerator=np.nansum(d*n/2,axis=0)
        freqs[row]=np.divide(numerator,denominator,out=np.full(len(called),np.nan),
                             where=(called>=min_called)&(denominator>0))
    return freqs


def lfmm_gram(dose, markers):
    gram = np.zeros((len(dose), len(dose)))
    for start in range(0, len(markers), MARKER_BATCH):
        block = dose[:, markers[start:start+MARKER_BATCH]].astype(float, order='C')
        block -= block.mean(axis=0)
        gram += block @ block.T
    return gram


def prepare(config, out):
    variables=config['environments']
    geo=['lon','lat']
    n_geo = len(geo) if config['adjust_geography'] else 0
    blocks=['block'] if config['rda_blocked'] or config['ml']['outer_unit']=='block' else []
    samples=read_ids(config['samples'],['sample','group'])
    groups=read_ids(config['groups'],['group',*variables,*geo,*blocks]).set_index('group')
    if samples['sample'].duplicated().any() or not groups.index.is_unique:
        raise ValueError('Frozen samples and group metadata require unique keys.')
    if set(samples['group'])!=set(groups.index):
        raise ValueError('Sample groups and group table must contain exactly the same group IDs.')
    groups=groups.sort_index()
    numeric=groups[variables+geo].to_numpy(float)
    if not np.isfinite(numeric).all():
        raise ValueError('Environment and geographic columns must be finite numeric values.')
    if geo and (not groups.lon.between(-180,180).all() or not groups.lat.between(-90,90).all()):
        raise ValueError('Longitude or latitude is outside its valid range.')
    counts=samples.groupby('group').size().reindex(groups.index)
    if (counts<config['min_called_per_group']).any():
        raise ValueError('A group has fewer individuals than min_called_per_group.')
    if len(groups)-1-10-len(variables)-n_geo<1:
        raise ValueError('PC10 partial RDA requires positive residual degrees of freedom.')
    if len(samples)-1-10-len(variables)-n_geo-config['lfmm_k']<1:
        raise ValueError('PC10 LFMM2 requires positive residual degrees of freedom.')
    diagnose(groups, variables + (geo if n_geo else []), 'group', 0)
    if config['ml']['outer_unit'] == 'block' and groups['block'].nunique() < 4:
        raise ValueError('ML requires at least four nonempty holdout blocks.')
    if config['rda_blocked'] and prod(factorial(size) for size in groups.groupby('block').size()) < 20:
        raise ValueError('The RDA blocks allow fewer than 19 non-identity permutations.')
    ids=samples['sample'].tolist()
    log(f'Validated {len(ids)} samples and {len(groups)} environment groups; reading genotype calls.')
    if config['genotype_format']=='vcf_bcf':
        dose,ploidy,catalog=query_bcf(config['genotype'],ids,config.get('bcftools','bcftools'))
    else:
        dose,ploidy,catalog=dosage_table(config['genotype'],ids)
    log(f'Read {len(catalog)} ALT columns; computing PCA and group frequencies.')
    pcs,variance,variable=pca(dose)
    pc_names=[f'PC{i}' for i in range(1,11)]
    pc_frame=pd.DataFrame(pcs,index=ids,columns=pc_names)
    pcs_group=pc_frame.groupby(samples.set_index('sample')['group']).mean().reindex(groups.index)
    group_meta=groups.join(pcs_group).assign(n_individuals=counts)
    subject_meta=samples.set_index('sample').join(groups,on='group').join(pc_frame)
    out.mkdir(parents=True,exist_ok=True)
    write_diagnostics(group_meta, subject_meta, config, PCS, out)
    f=make_group_frequencies(dose,ploidy,samples['group'].to_numpy(),groups.index,config['min_called_per_group'])
    usable_groups = np.isfinite(f).sum(axis=0)
    called_individuals = np.isfinite(dose).sum(axis=0)
    keep_rda=(usable_groups == len(groups))&(np.var(np.nan_to_num(f),axis=0)>1e-12)
    keep_lfmm=(called_individuals == len(ids))&variable
    if keep_lfmm.sum()<max(3,config['lfmm_k']) or keep_rda.sum()<2:
        raise ValueError('Too few eligible loci for LFMM2 or RDA.')
    log(f'Writing method inputs: LFMM2 {keep_lfmm.sum()} ALT columns; RDA {keep_rda.sum()} ALT columns.')
    catalog.assign(pca_variable=variable,lfmm_complete_variable=keep_lfmm,rda_complete_group_variable=keep_rda,
                   called_individuals=called_individuals,usable_environment_groups=usable_groups
                   ).to_csv(out/'marker_catalog.tsv.gz',sep='\t',index=False,compression=GZIP_TABLE)
    write_matrix(dose[:,keep_lfmm],ids,catalog.locus[keep_lfmm],out/'lfmm_dosage.tsv.gz')
    if config.get('lfmm_solver') == 'gram':
        log('Computing shared LFMM2 Gram matrix.')
        gram = lfmm_gram(dose, np.flatnonzero(keep_lfmm))
        write_matrix(gram, ids, ids, out/'lfmm_gram.tsv.gz')
    write_matrix(f[:,keep_rda],groups.index,catalog.locus[keep_rda],out/'rda_frequency.tsv.gz')
    write_matrix(f,groups.index,catalog.locus,out/'group_frequency_all.tsv.gz')
    group_meta.to_csv(out/'group_design.tsv',sep='\t',index_label='id')
    subject_meta.to_csv(out/'individual_design.tsv',sep='\t',index_label='id')
    pd.DataFrame({'component':np.arange(1,len(variance)+1),'eigenvalue':variance,
                  'fraction_total':variance/variance.sum()}).to_csv(out/'pca_eigenvalues.tsv',sep='\t',index=False)
    settings={k:v for k,v in config.items() if k not in ['genotype','samples','groups']}
    settings.update({'individuals':len(ids),'coordinate_groups':len(groups),'allele_columns':len(catalog),
                     'pca_markers':int(variable.sum()),'lfmm_markers':int(keep_lfmm.sum()),
                     'rda_markers':int(keep_rda.sum()),'pc_counts':PCS})
    (out/'settings.json').write_text(json.dumps(settings,indent=2)+'\n')
    print(f'{len(ids)} individuals, {len(groups)} groups, LFMM2 {keep_lfmm.sum()} loci, RDA {keep_rda.sum()} loci')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('config',type=Path)
    ap.add_argument('output',type=Path)
    args=ap.parse_args()
    prepare(load_config(args.config.resolve()),args.output)
