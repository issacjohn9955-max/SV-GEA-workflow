"""Fig. 1A standalone proxy maps and Fig. 1D–E archived genomic structure."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from figures.shared.contract import FIGURES, GEA_CLASSIFICATION, POPULATION, ROOT
from figures.shared.v2 import MUTED, heading, rings, save, world
from matplotlib.collections import LineCollection


def render(out):
    source = FIGURES / 'fig1/data/genome_pca/final1505_genome_PC1_PC10.tsv'
    eigen = ROOT / 'docs/parameter_review_20261202/final1505_genome_pca_all_eigenvalues.tsv'
    scores = pd.read_csv(source, sep='\t').set_index('sample')
    values = pd.read_csv(eigen, sep='\t')
    frozen = pd.read_csv(ROOT / 'final_panel/samples.tsv', sep='\t').set_index('sample')
    classes = pd.read_csv(GEA_CLASSIFICATION, sep='\t').set_index('sample')
    if (len(scores) != 1505 or not scores.index.equals(frozen.index) or not scores.index.is_unique
            or not classes.loc[frozen.index, 'group'].equals(frozen.group)
            or not np.isfinite(scores.to_numpy()).all()):
        raise ValueError('PCA sample mapping or dimensions differ from the frozen panel.')
    np.testing.assert_allclose(scores.T @ scores, np.diag(values.eigenvalue.head(10)), atol=1e-9)
    np.testing.assert_allclose(values.PVE.sum(), 1)
    np.testing.assert_allclose(values.PVE.cumsum(), values.cumulative_PVE)
    data = scores.join(classes)
    group_points = data.groupby('group').agg(lon=('lon', 'first'), lat=('lat', 'first'), n=('group', 'size'))
    labels = data.groupby('group').English_name.agg(lambda names: names.value_counts().sort_index().idxmax())
    group_points = group_points.join(labels.rename('label'))
    subgroup_source = FIGURES / 'fig3/data/v2'
    local = pd.read_csv(subgroup_source / 'loco_chinese_indigenous_scores.tsv', sep='\t').set_index('sample')
    local_variance = pd.read_csv(subgroup_source / 'loco_chinese_indigenous_eigen.tsv', sep='\t')
    subset = data[data.population_category.eq('Chinese indigenous')]
    if not local.index.equals(subset.index):
        raise ValueError('Subgroup PCA membership differs from the Chinese indigenous classification.')
    sizes = (10.4, 7)
    dest = out / 'output/v2' / 'paper'
    for suffix, bounds, title in [('world', (-180, 180, -52, 79), 'Global proxy locations'),
                                  ('china', (72, 136, 17, 55), 'Proxy locations in China and nearby regions')]:
        fig, ax = plt.subplots(figsize=sizes)
        world(ax, bounds)
        shown = group_points[group_points.lon.between(*bounds[:2]) & group_points.lat.between(*bounds[2:])]
        if suffix == 'china':
            ax.add_collection(LineCollection(rings('china_provinces.geojson'), colors='#96a2aa', linewidths=.33))
            # Side labels are spread evenly within each column in latitude order.
            featured = shown.nlargest(8, 'n')
            for side, selected, lx in [('left', featured[featured.lon.lt(110)], 74),
                                       ('right', featured[featured.lon.ge(110)], 134)]:
                selected = selected.sort_values('lat')
                targets = np.linspace(24, 50, len(selected)) if len(selected) > 1 else [36]
                for target, row in zip(targets, selected.itertuples()):
                    ax.annotate(f'{row.label} · {row.Index}', (row.lon, row.lat), (lx, target),
                                ha='left' if side == 'left' else 'right', va='center', fontsize=7,
                                bbox={'facecolor':'white', 'edgecolor':'none', 'alpha':.84, 'pad':1},
                                arrowprops={'arrowstyle':'-', 'lw':.5, 'color':MUTED}, zorder=4)
        ax.scatter(shown.lon, shown.lat, s=5 * shown.n, color=POPULATION['Chinese indigenous'],
                   edgecolor='white', linewidth=.45, alpha=.74, zorder=2)
        for n in (5, 25, 50):
            ax.scatter([], [], s=5*n, color=POPULATION['Chinese indigenous'], alpha=.74, label=str(n))
        ax.legend(title='Chickens per group', loc='lower left', ncols=3)
        heading(fig, title, 'Frozen GEA cohort · Representative climate coordinates')
        fig.subplots_adjust(top=.84, bottom=.12)
        save(fig, dest, 'Fig1A_' + suffix)
    fig, axes = plt.subplots(2, 2, figsize=sizes)
    for ax, (a, b, highlight) in zip(axes.flat, [(1, 2, False), (1, 3, False), (2, 3, False), (1, 2, True)]):
        x, y = f'PC{a}', f'PC{b}'
        for name, subset in data.groupby('population_category'):
            focus = name == 'Chinese indigenous'
            ax.scatter(subset[x], subset[y], s=10 if focus else 8, alpha=.65 if not highlight or focus else .25,
                       c=POPULATION.get(name, MUTED) if not highlight or focus else '#98a3ad',
                       linewidth=0, label=f'{name} ({len(subset):,})', zorder=3 if highlight and focus else 2)
        ax.set(xlabel=f'{x} ({100*values.PVE.iloc[a-1]:.2f}%)',
               ylabel=f'{y} ({100*values.PVE.iloc[b-1]:.2f}%)')
        if highlight:
            ax.set_title('Chinese indigenous chickens in the full-cohort projection')
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncols=2, bbox_to_anchor=(.5, .01))
    heading(fig, 'Genome-wide SV population structure', '1,505 chickens · 78,427 variable ALT columns · No LD pruning')
    fig.tight_layout(rect=(.025, .11, .99, .88), h_pad=1.3)
    save(fig, dest, 'Fig1D_genome_pca')
    fig, ax = plt.subplots(figsize=(7.8, 5.5))
    ax.scatter(local.PC1, local.PC2, color=POPULATION['Chinese indigenous'], s=12, alpha=.48, linewidth=0)
    ax.set(xlabel=f'PC1 ({100*local_variance.pve.iloc[0]:.2f}%)',
           ylabel=f'PC2 ({100*local_variance.pve.iloc[1]:.2f}%)')
    heading(fig, 'Chinese indigenous SV structure',
            '1,326 chickens · Subgroup PCA refit with Chr1 excluded · Independent axes')
    fig.subplots_adjust(left=.12, right=.96, top=.84, bottom=.13)
    save(fig, dest, 'Fig1D_subgroup_loco')
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.6))
    for ax, col, label in zip(axes, ('PVE', 'cumulative_PVE'), ('Variance explained (%)', 'Cumulative variance explained (%)')):
        sub = values.head(50)
        ax.plot(sub.component, sub[col] * 100, color=POPULATION['Selected breeds'], lw=1.4)
        for k in (3, 5, 10):
            val = sub[col].iloc[k-1] * 100
            ax.scatter(k, val, color=POPULATION['Selected breeds'], s=22, zorder=3)
            offsets = ({3: (18, 16), 5: (20, 8), 10: (22, -12)} if col == 'PVE'
                       else {3: (12, -19), 5: (24, 2), 10: (21, -12)})
            ax.annotate(f'PC{k}', (k, val), xytext=offsets[k], textcoords='offset points',
                        fontsize=8, ha='center', arrowprops={'arrowstyle': '-', 'lw': .45})
        ax.set(xlabel='Principal component', ylabel=label, xlim=(0, 51))
        ax.grid(axis='y', alpha=.2)
    heading(fig, 'Genome-wide SV PCA explained variance', 'PC3, PC5 and PC10 mark candidate adjustment configurations')
    fig.tight_layout(rect=(.025, .04, .99, .86))
    save(fig, dest, 'Fig1E_explained_variance')
    validation = out / 'validation'
    validation.mkdir(exist_ok=True, parents=True)
    (validation / 'v2_pca.json').write_text(json.dumps({
        'status': 'PASS', 'samples': len(scores), 'components': scores.shape[1],
        'score_gram_matches_eigenvalues': True,
        'sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in (source, eigen, ROOT / 'final_panel/samples.tsv', GEA_CLASSIFICATION,
                             subgroup_source / 'loco_chinese_indigenous_scores.tsv',
                             subgroup_source / 'loco_chinese_indigenous_eigen.tsv')},
    }, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=FIGURES / 'fig1')
    render(parser.parse_args().out)
