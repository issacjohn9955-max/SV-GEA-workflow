"""Check every released pilot GT against the selected joint and individual sources."""
import argparse
from pathlib import Path
import sys
import json

import pandas as pd
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from freeze_curated_window import bcftools, window_calls


def compare(args):
    plan = json.loads((args.pilot/'cohort_audit.json').read_text())
    private = pd.read_csv(args.key,sep='\t',dtype=str,keep_default_na=False)
    private = private[private.pilot_status.eq('pilot_included')]
    public = pd.read_csv(args.pilot/'samples.tsv',sep='\t',dtype=str)
    ids = bcftools(args.bcftools,'query','-l',args.pilot/'window.gt.bcf')
    if ids != private['sample'].tolist() or ids != public['sample'].tolist():
        raise ValueError('Public BCF, join table and private ID key differ.')
    joint = bcftools(args.bcftools,'query','-l',args.joint)
    ix = {s:i for i,s in enumerate(joint)}
    metadata = pd.read_csv(args.metadata,sep='\t',dtype=str,keep_default_na=False).set_index('id')
    row_indices = [ix.get(s) for s in private.vcf_sample_id]
    delta = {row.id:window_calls(args.bcftools, metadata.loc[row.id,'vcf'], plan['region'], 1)
             for row,i in zip(private.itertuples(),row_indices) if i is None}
    missing = np.zeros(len(ids),dtype=int)
    sites = 0
    for (observed,gt),(source,main) in zip(
            window_calls(args.bcftools,args.pilot/'window.gt.bcf',plan['region'],len(ids)),
            window_calls(args.bcftools,args.joint,plan['region'],len(joint)),strict=True):
        if observed != source:
            raise ValueError('Pilot window site key differs from the joint source.')
        for j,(sample,i) in enumerate(zip(private.id,row_indices)):
            if i is None:
                key,calls = next(delta[sample])
                if key != source:
                    raise ValueError('Individual call locus key changed.')
                expected = calls[0]
            else:
                expected = main[i]
            if gt[j] != expected:
                raise ValueError('Released GT string differs from the source.')
            missing[j] += int('.' in gt[j])
        sites += 1
    for records in delta.values():
        if next(records,None) is not None:
            raise ValueError('Individual source has an extra site.')
    if sites != plan['window_records']:
        raise ValueError('Window record count differs from the freeze receipt.')
    rate = 1-missing/sites
    return {'observed_GT_matches':sites*len(ids),'GT_differences':0,'n_samples':len(ids),'n_records':sites,
            'complete_GT_rate_min':float(rate.min()),'complete_GT_rate_median':float(np.median(rate)),
            'complete_GT_rate_max':float(rate.max()),'individuals_below_50pct_complete_GT':int((rate<.5).sum())}


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('pilot','key','metadata','joint','output'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--bcftools',default='bcftools')
    args = p.parse_args()
    data = json.dumps(compare(args),indent=2)+'\n'
    args.output.write_text(data)
    print(data,end='')
