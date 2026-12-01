"""Align a curated chicken SV cohort and build a portable, GT-only pilot window."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

CLIMATE = {'BIO3': 'bio3', 'BIO15': 'bio15', 'BIO18': 'bio18', 'wind_m_s': 'wind', 'srad_W_m2': 'srad'}
GEOGRAPHY = {'longitude': 'lon', 'latitude': 'lat'}


def bcftools(tool, *args):
    return subprocess.check_output([tool, *map(str, args)], text=True).splitlines()


def window_calls(tool, path, region, sample_count):
    args = [tool, 'query', '-r', region, '--regions-overlap', '0',
            '-f', r'%CHROM\t%POS\t%END\t%ID\t%REF\t%ALT[\t%GT]\n', str(path)]
    with subprocess.Popen(args, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 6 + sample_count:
                proc.kill()
                raise ValueError(f'Wrong GT column count in {path.name}')
            yield tuple(fields[:6]), fields[6:]
        if proc.wait():
            raise RuntimeError(f'bcftools query failed: {path}')


def freeze(args):
    meta = pd.read_csv(args.metadata, sep='\t', dtype=str, keep_default_na=False, encoding='utf-8-sig')
    for key in ('id', 'vcf_sample_id'):
        if meta[key].eq('').any() or not meta[key].is_unique:
            raise ValueError(f'Expected unique nonempty {key}')
    if not meta.analysis_status.eq('保留').all():
        raise ValueError('Supply the retained-only curated metadata.')
    regular = meta.joint_vcf_column.ne('')
    jwt = bcftools(args.bcftools, 'query', '-l', args.joint)
    if len(set(jwt)) != len(jwt) or set(jwt) != set(meta.loc[regular, 'vcf_sample_id']):
        raise ValueError('Joint VCF header and curated IDs differ.')
    if set(jwt) & set(meta.loc[~regular, 'vcf_sample_id']):
        raise ValueError('A supplementary sample also occurs in the joint VCF.')
    joint_index = {sample: i for i, sample in enumerate(jwt)}
    claimed = meta.loc[regular, ['vcf_sample_id','joint_vcf_column']]
    if any(int(column) != 10 + joint_index[sample] for sample, column in claimed.itertuples(index=False,name=None)):
        raise ValueError('Curated 1-based VCF columns disagree with the joint header.')
    meta = meta.rename(columns={**CLIMATE, **GEOGRAPHY, 'group':'source_group'}).sort_values('id').reset_index(drop=True)
    regular = meta.joint_vcf_column.ne('')
    for row in meta.loc[~regular].itertuples():
        if bcftools(args.bcftools, 'query', '-l', row.vcf) != [row.vcf_sample_id]:
            raise ValueError(f'Unexpected individual VCF header for {row.id}')
    variables = list(CLIMATE.values())
    place = list(GEOGRAPHY.values())
    names = place + variables
    specified = meta[names].ne('')
    if (specified.any(axis=1) & ~specified.all(axis=1)).any():
        raise ValueError('Partially specified climate/coordinate record.')
    available = specified.all(axis=1)
    meta[names] = meta[names].replace('', np.nan).apply(pd.to_numeric, errors='raise')
    if not np.isfinite(meta.loc[available, names]).all().all():
        raise ValueError('Nonfinite coordinate or climate values.')
    geo = meta.loc[available]
    if not geo.lon.between(-180, 180, inclusive='left').all() or not geo.lat.between(-90, 90, inclusive='neither').all():
        raise ValueError('Invalid coordinates.')
    by_point = geo.groupby(place, sort=True)
    if by_point[variables].nunique().gt(1).any().any():
        raise ValueError('Conflicting climate at an identical point.')
    groups = by_point[variables].first().join(by_point.size().rename('n_samples')).reset_index()
    groups['group'] = [f'E{i:03d}' for i in range(1, len(groups)+1)]
    groups['block'] = 'G' + ((groups.lon+180)//args.block_degrees).astype(int).astype(str) + '_' + (
        ((groups.lat+90)//args.block_degrees).astype(int).astype(str))
    meta = meta.merge(groups[place+['group', 'block', 'n_samples']], on=place, how='left', validate='many_to_one')
    meta['sample'] = [f'P{i:04d}' for i in range(1, len(meta)+1)]
    meta['pilot_status'] = np.select(
        [meta.group.isna(), meta.n_samples.lt(args.min_group)], ['hold_environment', 'hold_small_group'],
        default='pilot_included')
    selected = meta[meta.pilot_status.eq('pilot_included')].copy()

    region_match = re.fullmatch(r'([^:]+):(\d+)-(\d+)', args.region)
    if not region_match or not (1 <= int(region_match[2]) <= int(region_match[3])):
        raise ValueError('Provide one 1-based inclusive region such as 1:1-10000000')
    contig = region_match[1]
    line = next((l for l in bcftools(args.bcftools, 'view', '-h', args.joint)
                 if l.startswith(f'##contig=<ID={contig},') or l == f'##contig=<ID={contig}>'), None)
    if line is None:
        raise ValueError(f'Missing {contig} contig header.')
    length = re.search(r'length=(\d+)', line)
    if length and int(region_match[3]) > int(length[1]):
        raise ValueError('Region extends outside the reference contig.')

    sources = list(window_calls(args.bcftools, args.joint, args.region, len(jwt)))
    keys = [key for key, _ in sources]
    if not keys or len(keys) != len(set(keys)):
        raise ValueError('Empty or duplicate site keys in the joint interval.')
    later = {}
    for row in meta[meta.joint_vcf_column.eq('')].itertuples():
        rows = list(window_calls(args.bcftools, row.vcf, args.region, 1))
        if [key for key, _ in rows] != keys:
            raise ValueError(f'Individual call keys differ from the joint VCF: {row.id}')
        later[row.id] = [gt[0] for _, gt in rows]
    selected_joint = [joint_index.get(k) for k in selected.vcf_sample_id]
    args.out.mkdir(parents=True, exist_ok=True)
    args.local.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out) as tmp:
        vcf = Path(tmp)/'window.vcf'
        bcf = Path(tmp)/'window.gt.bcf'
        with vcf.open('w') as stream:
            stream.write('##fileformat=VCFv4.2\n'+line+'\n')
            stream.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position on the original panel">\n')
            stream.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Observed genotype">\n')
            stream.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(selected['sample'])+'\n')
            for i, ((chrom, pos, end, var, ref, alt), gt) in enumerate(sources):
                calls = [gt[j] if j is not None else later[k][i] for k,j in zip(selected.id,selected_joint)]
                stream.write('\t'.join((chrom, pos, var, ref, alt, '.', '.', f'END={end}', 'GT', *calls))+'\n')
        subprocess.run([args.bcftools, 'view', '--no-version', '-Ob', '-o', str(bcf), str(vcf)], check=True)
        if bcftools(args.bcftools, 'query', '-l', bcf) != selected['sample'].tolist():
            raise ValueError('Portable BCF header and environment rows differ.')
        bcf.replace(args.out/'window.gt.bcf')

    included = groups[groups.n_samples.ge(args.min_group)]
    selected[['sample','group']].to_csv(args.out/'samples.tsv', sep='\t', index=False)
    included[['group',*variables,'lon','lat','block','n_samples']].to_csv(args.out/'groups.tsv', sep='\t', index=False)
    meta.loc[meta.group.notna(), ['sample','group','block','pilot_status',*place,*variables]].to_csv(
        args.out/'aligned_environment.tsv', sep='\t', index=False)
    meta[['sample','id','vcf_sample_id','joint_vcf_column','display_breed','sources','genotype_storage',
          'geography_status','geography_precision','environment_point_basis','group','block','pilot_status',
          *place,*variables]].to_csv(args.local/'sample_id_key_and_disposition.tsv', sep='\t', index=False)
    meta.loc[meta.pilot_status.ne('pilot_included'), ['id','display_breed','genotype_storage',
          'geography_location','geography_status','geography_remaining_question','group','pilot_status']].to_csv(
        args.local/'pilot_held_samples.tsv', sep='\t', index=False)
    counts = {
        'region': args.region, 'coordinate_rule': 'VCF POS, 1-based inclusive',
        'retained_registry': len(meta), 'joint_vcf_header_samples': len(jwt),
        'individual_call_headers_verified': len(later),
        'individual_call_site_keys_match': len(later), 'window_records': len(keys),
        'environment_aligned': int(available.sum()), 'environment_groups': len(groups),
        'pilot_dispositions': dict(Counter(meta.pilot_status)),
        'pilot_joint_samples': int(selected.joint_vcf_column.ne('').sum()),
        'pilot_individual_calls': int(selected.joint_vcf_column.eq('').sum()),
        'pilot_groups': len(included), 'pilot_spatial_blocks': int(included.block.nunique()),
        'block_degrees': args.block_degrees, 'min_group': args.min_group,
        'min_global_dp_gq_eligible_fraction': float(meta.DP_GQ_rate.astype(float).min()),
        'window_site_key_sha256': sha256('\n'.join('\t'.join(k) for k in keys).encode()).hexdigest()
    }
    (args.out/'cohort_audit.json').write_text(json.dumps(counts, indent=2)+'\n')
    print(json.dumps(counts, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('metadata','joint','out','local'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--bcftools', default='bcftools')
    parser.add_argument('--region', default='1:1-10000000')
    parser.add_argument('--min-group', type=int, default=3)
    parser.add_argument('--block-degrees', type=float, default=5)
    args = parser.parse_args()
    if args.min_group < 1 or not np.isfinite(args.block_degrees) or args.block_degrees <= 0:
        parser.error('positive group and block settings are required')
    freeze(args)
