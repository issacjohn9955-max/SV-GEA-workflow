"""Plot candidate callability, omission sensitivity, local LD support and ATAC context."""
import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from figures.shared.contract import CLIMATE, FIGURES, FROZEN_GROUPS
from figures.shared.v2 import MUTED, heading, save

FIG4 = FIGURES / 'fig4'
SENS = FIGURES / 'fig3/data/v2'
KEY = ['locus', 'environment']


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', **kwargs)


def labels_for(candidates):
    return candidates.locus + ' × ' + candidates.environment.str.upper()


def ldsupport(candidates, data):
    folder = FIG4 / 'fig4F_local_LD/data'
    reports = []
    for row in candidates.itertuples():
        key = f'{row.locus}__{row.environment.upper()}'
        for label, size in [('all', 1505), ('chinese_indigenous', 1326)]:
            pairs = read(folder / f'{key}__{label}_pairs.tsv')
            if (pairs[['locus_a', 'locus_b']].duplicated().any()
                    or not pairs.n_pair.between(0, size).all()
                    or not pairs.r2.dropna().between(0, 1).all()):
                raise ValueError(f'Invalid LD support for {key}.')
            diagonal = pairs[pairs.locus_a.eq(pairs.locus_b)]
            by_mark = diagonal.set_index('locus_a').n_pair
            if not (pairs.n_pair.le(pairs.locus_a.map(by_mark)) & pairs.n_pair.le(pairs.locus_b.map(by_mark))).all():
                raise ValueError('Pairwise called sample count exceeds marker-specific called count.')
            focal = pairs[(pairs.locus_a.eq(row.locus) | pairs.locus_b.eq(row.locus))
                          & pairs.locus_a.ne(pairs.locus_b)]
            strong = focal.nlargest(1, 'r2')
            reports.append((row.locus, row.environment, label, size, len(diagonal), len(pairs),
                            int(pairs.r2.notna().sum()), pairs.n_pair.min(), pairs.n_pair.median(), pairs.n_pair.max(),
                            len(focal), focal.r2.max(), strong.n_pair.iloc[0] if len(strong) else np.nan))
    df = pd.DataFrame(reports, columns=KEY + ['population', 'roster_n', 'markers', 'pairs', 'pairs_estimable',
                     'min_pair_n', 'median_pair_n', 'max_pair_n', 'focus_pairs', 'max_focal_r2', 'max_focal_r2_pair_n'])
    df.to_csv(data / 'ld_pair_support.tsv', sep='\t', index=False)
    return df


def bootstrap_frequencies(calls, out):
    sites = read(FROZEN_GROUPS)
    rows = []
    rng = np.random.default_rng(4122026)
    physical = calls.drop_duplicates(['locus', 'cohort', 'group'])
    for key, group in physical.merge(sites[['group', 'block']], on='group', validate='many_to_one').groupby(
            ['locus', 'cohort'], sort=False):
        clusters = group.groupby('block')[['alt_count', 'called_ploidy']].sum()
        n = len(clusters)
        count = rng.multinomial(n, np.full(n, 1/n), size=4000)
        stats = count @ clusters.to_numpy()
        ratios = np.divide(stats[:,0], stats[:,1], out=np.full(len(stats), np.nan), where=stats[:,1] > 0)
        lo, hi = np.nanquantile(ratios, [.025, .975])
        rows.append((*key, len(group), n, group.n_individuals.sum(), group.n_called.sum(),
                     group.alt_count.sum()/group.called_ploidy.sum(), lo, hi, np.isfinite(ratios).sum()))
    columns = ['locus', 'cohort', 'n_groups', 'n_blocks', 'n_individuals', 'n_called', 'alt_frequency', 'lo', 'hi',
                     'valid_draws']
    estimates = pd.DataFrame(rows, columns=columns)
    frame = calls[KEY].drop_duplicates().merge(estimates, on='locus', validate='many_to_many')
    frame.to_csv(out / 'pooled_frequency_block_bootstrap.tsv', sep='\t', index=False)
    return frame


def render(out):
    candidates = read(FIG4 / 'data/candidate_registry.tsv')
    calls = read(SENS / 'candidate_callability.tsv')
    influence = read(SENS / 'candidate_influence.tsv')
    rank = read(SENS / 'candidate_partial_rank.tsv').query('model == "pilot_PC3"').set_index(KEY)
    if not (calls.n_called.le(calls.n_individuals) & calls.alt_count.le(calls.called_ploidy)).all():
        raise ValueError('Candidate callability or ploidy counts disagree.')
    data = out / 'data/v2'
    data.mkdir(exist_ok=True, parents=True)
    ld = ldsupport(candidates, data)
    pooled = bootstrap_frequencies(calls, data)
    calls.assign(missing_rate=1-calls.n_called/calls.n_individuals).to_csv(
        data / 'candidate_group_denominators.tsv', sep='\t', index=False)
    peaks = read(FIG4 / 'data/v2/atac_nearby_peaks.tsv')
    sample_ids = read(FIG4 / 'data/v2/atac_sources.tsv')
    unique = candidates.drop_duplicates('locus')
    folder = out / 'output/v2' / 'paper'
    large = (10.3, 6.45)
    fig, axes = plt.subplots(1, 2, figsize=large, gridspec_kw={'width_ratios': [1.1, 1.15]})
    order = labels_for(candidates)
    positions = np.arange(len(order))[::-1]
    for i, cohort in enumerate(['full', 'Chinese indigenous']):
        color = ['#466b85', '#288176'][i]
        p = candidates[KEY].merge(pooled[pooled.cohort.eq(cohort)], on=KEY, validate='one_to_one')
        y = positions + (.15-i*.30)
        axes[0].hlines(y, p.lo, p.hi, color=color, lw=1.2)
        axes[0].scatter(p.alt_frequency, y, color=color, s=27, label=cohort.capitalize(), zorder=3)
        d = candidates[KEY].merge(ld[ld.population.eq(['all','chinese_indigenous'][i])], on=KEY, validate='one_to_one')
        axes[1].hlines(y, d.min_pair_n, d.max_pair_n, color=color, lw=1.2)
        axes[1].scatter(d.median_pair_n, y, color=color, s=27, zorder=3)
    axes[0].set(yticks=positions, yticklabels=order, xlabel='Pooled ALT frequency',
                title='95% block-bootstrap intervals')
    axes[0].legend(loc='upper center', bbox_to_anchor=(.55, -.12), ncols=2, fontsize=8)
    axes[1].set(yticks=positions, yticklabels=[], xlabel='Jointly called chickens per ALT pair',
                title='Local pairwise LD denominators', xlim=(0, 1570))
    for ax in axes:
        ax.set_ylim(-.5, len(order)-.5)
        ax.grid(axis='x', alpha=.18)
    heading(fig, 'Candidate frequency and LD support', 'Pooled observed ploidy · LD support shown as median and full range')
    fig.subplots_adjust(left=.215, right=.98, top=.82, bottom=.21, wspace=.17)
    save(fig, folder, 'Fig4DF_frequency_ld_support')
    fig, ax = plt.subplots(figsize=large)
    for i, row in enumerate(candidates.itertuples()):
        y = positions[i]
        color = CLIMATE[row.environment]
        orig = rank.loc[(row.locus, row.environment), 'rho']
        for j, unit in enumerate(('environment_group', 'spatial_block')):
            inf = influence.query('locus == @row.locus and environment == @row.environment and omitted_unit == @unit')
            rng = inf.rho.min(), inf.rho.max()
            ax.hlines(y+(.13-j*.26), *rng, lw=3-j, color=color, linestyle='solid' if j == 0 else 'dotted')
        ax.scatter(orig, y, s=30, edgecolor=color, facecolor='white', linewidth=1.15, zorder=3)
    ax.axvline(0, color=MUTED, linewidth=.65)
    ax.plot([], [], '-', c=MUTED, lw=2.5, label='Drop one group')
    ax.plot([], [], ':', c=MUTED, lw=1.6, label='Drop one block')
    ax.plot([], [], 'o', mec=MUTED, mfc='white', label='All groups')
    ax.legend(loc='upper center', bbox_to_anchor=(.5, -.13), ncols=3, fontsize=8)
    ax.set(yticks=positions, yticklabels=order, ylim=(-.5, len(order)-.5),
           xlabel='PC3 + geography partial rank ρ')
    ax.grid(axis='x', alpha=.18)
    heading(fig, 'Influence of environment groups and blocks',
            'Ranges across 84 group omissions and 34 spatial-block omissions per prespecified candidate')
    fig.subplots_adjust(left=.225, right=.97, top=.83, bottom=.23)
    save(fig, folder, 'Fig4E_influence')
    fig, axes = plt.subplots(1, 3, figsize=large, sharey=True)
    marks = ['#557f93', '#8d725d']
    for ax, row in zip(axes, unique.itertuples()):
        ps = peaks[peaks.locus.eq(row.locus)]
        base = row.vcf_pos
        for y, sample in enumerate(sample_ids.itertuples()):
            exact = ps[ps.accession.eq(sample.accession)]
            for peak in exact.itertuples():
                left, right = (peak.peak_start0-base)/1000, (peak.peak_end0-base)/1000
                color = marks[int(sample.sample.startswith('LL'))]
                ax.hlines(y, left, right, lw=3, color=color)
                ax.scatter((left+right)/2, y, marker='|', s=28, color=color, linewidth=.75, zorder=3)
        ax.axvspan((row.deleted_start-1-base)/1000, (row.deleted_end-base)/1000, color='#d98557',
                   alpha=.36, linewidth=.2)
        ax.axvline(0, color=MUTED, ls=':', linewidth=.55)
        ax.set(yticks=range(len(sample_ids)), yticklabels=sample_ids['sample'],
               xlabel='Distance from VCF anchor (kb)', xlim=(-20, (row.deleted_end-base)/1000+20))
        ax.set_title(row.locus, fontsize=9)
        ax.grid(axis='y', alpha=.19)
    axes[0].invert_yaxis()
    fig.legend(handles=[Patch(color=marks[0], label='FL peak'), Patch(color=marks[1], label='LL peak'),
                        Patch(facecolor='#d98557', alpha=.36, label='Deleted span')],
               loc='lower center', bbox_to_anchor=(.5, .018), ncols=3)
    heading(fig, 'Abdominal-fat ATAC-seq peaks near candidate deletions',
            'GSE255760 · Six deposited GRCg7b peak sets · Zero direct overlaps with the three deleted spans')
    fig.subplots_adjust(left=.10, right=.985, top=.81, bottom=.195, wspace=.19)
    save(fig, folder, 'Fig4G_atac_context')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=FIG4)
    render(parser.parse_args().out)
