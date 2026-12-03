"""Render formal genome-wide GRCg7b results after validating their analysis identity."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from figures.shared.contract import CLIMATE, ENV, FIGURES, ROOT
from figures.shared.v2 import MUTED, heading, save

STAT_COLUMNS = ['locus', 'environment', 'p', 'q', 'status', 'robust_candidate']
MARKER_COLUMNS = ['locus', 'chrom', 'position', 'end', 'record_id', 'alt_index', 'sv_type']
EXPECTED_CONTIGS = FIGURES / 'fig3/data/v2/grcg7b_contigs.tsv'
EXPECTED_ALT_IDENTITY = EXPECTED_CONTIGS.with_name('grcg7b_alt_identity.json')
IDENTITY_COLUMNS = ['locus', 'chrom', 'position', 'end', 'record_id', 'alt_index']
SV_TYPE = {'insertion': '#487e81', 'deletion': '#af7051', 'complex': '#80779d', 'other': '#75818b'}


def read(path):
    return pd.read_csv(path, sep='\t', dtype={'chrom': str})


def marker_identity(markers):
    """Hash the identity of each ALT column in deterministic locus order."""
    identity = markers[IDENTITY_COLUMNS].sort_values('locus')
    h = hashlib.sha256()
    for locus, chrom, pos, end, record, alt in identity.itertuples(index=False, name=None):
        key = [str(locus), str(chrom), int(pos), int(end), str(record), int(alt)]
        h.update((json.dumps(key, separators=(',', ':'), ensure_ascii=True) + '\n').encode())
    return h.hexdigest()


def validate(markers, stats, contigs, alpha, environments=ENV):
    if not set(MARKER_COLUMNS) <= set(markers) or not set(STAT_COLUMNS) <= set(stats):
        raise ValueError('Required marker or association fields are missing.')
    if (not 0 < alpha < 1 or markers.locus.duplicated().any() or contigs.chrom.duplicated().any()
            or stats.duplicated(['locus', 'environment']).any()
            or not markers.chrom.isin(contigs.chrom).all() or not markers.sv_type.isin(SV_TYPE).all()):
        raise ValueError('Invalid threshold, unique key, chromosome or SV type.')
    if markers[MARKER_COLUMNS].isna().any().any() or not stats[['locus', 'environment', 'status', 'robust_candidate']].notna().all().all():
        raise ValueError('Missing mapping or association status.')
    lengths = markers.chrom.map(contigs.set_index('chrom').length)
    integers = markers[['position', 'end', 'alt_index']].to_numpy(float)
    if (not np.equal(integers, np.floor(integers)).all() or not markers.position.ge(1).all()
            or not markers.end.ge(markers.position).all() or not markers.end.le(lengths).all()
            or not (markers.locus.str.extract(r'_A(\d+)$')[0].astype(float) == markers.alt_index).all()):
        raise ValueError('Invalid one-based GRCg7b coordinates or ALT index.')
    if (not stats.locus.isin(markers.locus).all() or set(stats.environment) != set(environments)
            or len(stats) != len(markers) * len(environments)
            or not stats.status.isin(['tested', 'untested']).all()
            or not stats.robust_candidate.isin([True, False]).all()):
        raise ValueError('Each ALT–environment combination requires one test or explicit untested status.')
    tested = stats.status.eq('tested')
    if (not stats.loc[tested, 'p'].between(0, 1).all() or not stats.loc[tested, 'q'].between(0, 1).all()
            or stats.loc[~tested, ['p', 'q']].notna().any().any()
            or (stats.robust_candidate & (~tested | stats.q.gt(alpha))).any()):
        raise ValueError('Candidate status and probability fields disagree.')
    return stats.merge(markers, on='locus', validate='many_to_one')


def build(markers, joined, contigs, alpha, note, tracks=ENV):
    autosomes = contigs.chrom.str.fullmatch(r'\d+')
    regular = contigs[autosomes | contigs.chrom.isin(['Z', 'W'])].copy()
    regular['sort'] = regular.chrom.map(lambda chrom: int(chrom) if chrom.isdigit() else 100 if chrom == 'Z' else 101)
    regular = regular.sort_values('sort')
    other = contigs[~contigs.chrom.isin(regular.chrom)].sort_values('chrom')
    chroms = pd.concat([regular, other], ignore_index=True)
    gap = 0.012
    span = 2 * np.pi - gap * len(chroms)
    angular = chroms.length / chroms.length.sum() * span
    start = (angular + gap).cumsum() - angular - gap
    offset = dict(zip(chroms.chrom, start))
    slope = span / chroms.length.sum()
    fig, ax = plt.subplots(figsize=(10, 8.5),
                           subplot_kw={'projection': 'polar'})
    ax.set_theta_zero_location('N')
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 1.10)
    ax.set_axis_off()
    for chrom, midpoint, width in zip(chroms.chrom, start+angular/2, angular):
        ax.bar(midpoint, .025, width=width, bottom=.962, color='#728d9d', linewidth=0)
        if width > .05:
            ax.text(midpoint, 1.03, chrom, fontsize=7, ha='center', va='center')
    # Density is counted per 1 Mb of actual bin width, including terminal bins.
    density = markers.assign(bin=(markers.position-1)//1_000_000).groupby(['chrom', 'bin']).size().reset_index(name='alt_count')
    density['first'] = 1_000_000*density['bin']
    remaining = density.chrom.map(chroms.set_index('chrom').length) - density['first']
    width = np.minimum(1_000_000, remaining)
    rate = density.alt_count / (width / 1_000_000)
    theta = density.chrom.map(offset) + slope*(density['first'] + width/2)
    ax.bar(theta, .065*np.sqrt(rate/rate.max()), width=slope*width, bottom=.878, color='#657f91', linewidth=0)
    theta = markers.chrom.map(offset) + slope*(markers.position-1)
    order = {st: i for i, st in enumerate(SV_TYPE)}
    for st, ii in markers.groupby('sv_type').groups.items():
        ax.scatter(theta.loc[ii], np.full(len(ii), .820 + .011*order[st]), s=.5, c=SV_TYPE[st],
                   alpha=.29, linewidth=0, rasterized=True)
    mapped = joined[joined.status.eq('tested')].copy()
    mapped['angle'] = mapped.chrom.map(offset) + slope*(mapped.position-1)
    mapped['score'] = -np.log10(mapped.p.clip(lower=np.finfo(float).tiny))
    maximum = max(1, mapped.score.max()) if len(mapped) else 1
    theta_circle = np.linspace(0, 2*np.pi, 300)
    colors = plt.get_cmap("tab10")
    for i, env in enumerate(tracks):
        sub = mapped[mapped.environment.eq(env)]
        floor = .70 - .12*i
        ax.plot(theta_circle, np.full(300, floor), color='#d8e1e6', lw=.45)
        radii = floor+.09*sub.score/maximum
        sig = sub.q.le(alpha)
        ax.scatter(sub.angle[~sig], radii[~sig], s=.7, color='#80929d', alpha=.23, linewidth=0, rasterized=True)
        ax.scatter(sub.angle[sig], radii[sig], s=5, color=CLIMATE.get(env,colors(i % 10)), alpha=.75, linewidth=0)
        robust = sub.robust_candidate.astype(bool)
        ax.scatter(sub.angle[robust], radii[robust], s=15, facecolors='none', edgecolors='#192a31', lw=.55)
    ax.text(.5, .5, 'GRCg7b', transform=ax.transAxes, ha='center', va='center', fontsize=9, weight='bold')
    heading(fig, 'Genome-wide SV–environment associations',
            f'{note} · Outer tracks: chromosome, ALT density and SV type')
    fig.text(.5, .058, 'Association tracks, outside to inside: ' + ', '.join(e.upper() for e in tracks)
             + f'  ·  Color: q ≤ {alpha:g}  ·  Open ring: robust candidate',
             ha='center', fontsize=8, color=MUTED)
    fig.text(.5, .035, f'Maximum association-track scale: −log₁₀(P) = {maximum:.2f} · '
             + 'SV types: ' + ', '.join(SV_TYPE), ha='center', fontsize=8, color=MUTED)
    fig.subplots_adjust(top=.88, bottom=.10)
    return fig


def formal(folder, out, tracks=None):
    receipt = json.loads((folder / 'manifest.json').read_text())
    acceptance = json.loads((ROOT / 'deployment/acceptance.json').read_text())
    if acceptance.get('state') != 'accepted' or not acceptance.get('model_configuration_sha256'):
        raise ValueError('Formal Circos is blocked pending the production statistical decision.')
    version = acceptance.get('genotype_version')
    if version not in ('final_panel', 'final_panel_imputed_v1'):
        raise ValueError('Unsupported reviewed genotype version.')
    lock = json.loads((ROOT / version / 'manifest.json').read_text())
    bcf = lock['files']['genotypes.gt.bcf']['sha256']
    reference_bcf = lock.get('source_sha256', bcf)
    if (receipt.get('panel_id') != lock['panel_id'] or receipt.get('scope') != 'formal_genome_wide'
            or receipt.get('production_config_sha256') != acceptance['model_configuration_sha256']
            or receipt.get('kind') != 'observed' or receipt.get('assembly') != 'GRCg7b'
            or receipt.get('coordinate_system') != 'vcf_1_based_inclusive'
            or receipt.get('bcf_sha256') != bcf
            or not receipt.get('p_definition') or not receipt.get('q_family')
            or not receipt.get('robust_candidate_rule') or not receipt.get('model_configuration')):
        raise ValueError('Require the approved observed formal run and GRCg7b coordinate provenance.')
    for name in ('markers.tsv.gz', 'associations.tsv.gz'):
        with (folder / name).open('rb') as stream:
            if hashlib.file_digest(stream, 'sha256').hexdigest() != receipt['sha256'][name]:
                raise ValueError(f'Formal input checksum mismatch: {name}')
    markers, assoc, contigs = read(folder / 'markers.tsv.gz'), read(folder / 'associations.tsv.gz'), read(EXPECTED_CONTIGS)
    if len(markers) != 79_173 or markers.chrom.nunique() < 20:
        raise ValueError('Expected the complete genome-wide ALT catalog with explicit untested rows.')
    environments = receipt.get('environments', list(ENV))
    if (not 1 <= len(environments) <= 40 or len(set(environments)) != len(environments)
            or (len(environments) > len(ENV) and acceptance.get('environments') != environments)):
        raise ValueError('The complete environment family must be declared and approved.')
    tracks = list(tracks or receipt.get('circos_tracks', environments[:5]))
    if not 1 <= len(tracks) <= 5 or len(set(tracks)) != len(tracks) or not set(tracks) <= set(environments):
        raise ValueError('Select one to five distinct tracks from the approved environment family.')
    joined = validate(markers, assoc, contigs, receipt['alpha'], environments)
    expected = json.loads(EXPECTED_ALT_IDENTITY.read_text())
    if expected['bcf_sha256'] != reference_bcf or marker_identity(markers) != expected['alt_identity_sha256']:
        raise ValueError('Formal ALT identifiers, graph record IDs and GRCg7b anchors differ from the frozen BCF.')
    if joined[joined.status.eq('tested')].chrom.nunique() < 20:
        raise ValueError('Analysis tests do not cover the genome-wide scope.')
    save(build(markers, joined, contigs, receipt['alpha'], receipt['p_definition'], tracks),
         out / 'paper', 'Fig3A_formal_circos')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('formal_results', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--tracks', nargs='+', help='Display one to five approved environments per page')
    args = parser.parse_args()
    formal(args.formal_results, args.out, args.tracks)
