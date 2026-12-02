"""Describe climate structure using one row per frozen environment group."""
import argparse
import json
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from figures.shared.contract import CLIMATE, ENV, FIGURES, FROZEN_GROUPS, GEA_CLASSIFICATION, PILOT_RESULTS, POPULATION, UNIT
from figures.shared.v2 import MUTED, heading, save, world

COLORS = POPULATION | {'Mixed': '#687781'}


def render(out):
    groups = pd.read_csv(FROZEN_GROUPS, sep='\t').set_index('group')
    classes = pd.read_csv(GEA_CLASSIFICATION, sep='\t')
    coverage = pd.crosstab(classes.group, classes.population_category).loc[groups.index]
    if (len(groups) != 84 or not groups.index.is_unique or groups.block.nunique() != 34
            or not np.array_equal(coverage.sum(axis=1), groups.n_samples)
            or not np.isfinite(groups[ENV].to_numpy()).all()):
        raise ValueError('Invalid frozen climate, coverage or spatial grouping.')
    dominant = coverage.idxmax(axis=1).where(coverage.max(axis=1) > coverage.sum(axis=1) / 2, 'Mixed')
    x = groups[ENV]
    center, scale = x.mean(), x.std(ddof=1)
    u, s, v = np.linalg.svd((x - center) / scale, full_matrices=False)
    orient = np.sign(v[np.arange(len(s)), np.abs(v).argmax(axis=1)])
    scores = u * s * orient
    eigen = s**2 / (len(groups) - 1)
    loadings = v.T * orient * np.sqrt(eigen)
    np.testing.assert_allclose(np.cov(scores.T), np.diag(eigen), atol=1e-12)
    np.testing.assert_allclose(eigen.sum(), len(ENV))
    pcs = [f'PC{i}' for i in range(1, 6)]
    dest = out / 'data/v2'
    dest.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(scores, columns=pcs, index=groups.index).join(coverage).assign(
        population=dominant, block=groups.block).to_csv(dest / 'scores.tsv', sep='\t')
    pd.DataFrame(loadings, columns=pcs, index=ENV).to_csv(dest / 'loadings.tsv', sep='\t', index_label='environment')
    pd.DataFrame({'center': center, 'scale': scale}).to_csv(dest / 'standardization.tsv', sep='\t', index_label='environment')
    pd.DataFrame({'PC': pcs, 'eigenvalue': eigen, 'fraction': eigen/eigen.sum(),
                  'cumulative_fraction': np.cumsum(eigen/eigen.sum())}).to_csv(dest / 'variance.tsv', sep='\t', index=False)
    correlation = x.corr(method='spearman')
    correlation.to_csv(dest / 'spearman.tsv', sep='\t')
    vif = pd.read_csv(PILOT_RESULTS / 'prepared/environment_vif.tsv', sep='\t')
    vif.to_csv(dest / 'pilot_design_vif.tsv', sep='\t', index=False)
    extreme = []
    names = classes.groupby('group').English_name.agg(lambda v: '; '.join(sorted(set(v.dropna()))))
    source = classes.groupby('group').coordinate_evidence.agg(lambda v: '; '.join(sorted(set(v.dropna()))))
    for env in ENV:
        for tail, selection in [('low', x[env].nsmallest(3)), ('high', x[env].nlargest(3))]:
            for group, value in selection.items():
                extreme.append((env, tail, group, value, dominant[group],
                                groups.loc[group, 'n_samples'], names[group], source[group]))
    pd.DataFrame(extreme, columns=['environment', 'tail', 'group', 'value', 'category', 'n_samples',
                                   'reviewed_names', 'coordinate_evidence']).to_csv(dest / 'extremes.tsv', sep='\t', index=False)
    target = out / 'output/v2' / 'paper'
    large = (10.3, 7.1)
    fig, axes = plt.subplots(2, 2, figsize=large)
    for name, ax in zip(('scores', 'biplot'), axes[0]):
        for cat in dominant.unique():
            mask = dominant.eq(cat).to_numpy()
            ax.scatter(scores[mask, 0], scores[mask, 1], s=22, color=COLORS.get(cat, MUTED),
                       linewidth=.3, edgecolor='white', label=f'{cat} ({mask.sum()})', zorder=3)
        for line in ('axhline', 'axvline'):
            getattr(ax, line)(0, lw=.5, color='#bbc5cb', zorder=1)
        ax.set(xlabel=f'PC1 ({100*eigen[0]/eigen.sum():.1f}%)',
               ylabel=f'PC2 ({100*eigen[1]/eigen.sum():.1f}%)',
               title='Environment group scores' if name == 'scores' else 'Climate biplot')
        if name == 'biplot':
            for i, env in enumerate(ENV):
                vx, vy = 2.5 * loadings[i, :2]
                ax.annotate('', (vx, vy), (0, 0), arrowprops={'arrowstyle': '->', 'color': CLIMATE[env]})
                ax.annotate(env.upper(), (vx, vy), xytext=(3, {'bio18': 7, 'srad': -14}.get(env, 4 if vy >= 0 else -8)),
                            textcoords='offset points', fontsize=7, weight='bold',
                            ha='left' if vx >= 0 else 'right')
    ax = axes[1, 0]
    pos = np.arange(len(ENV))
    for j, delta in enumerate((-.17, .17)):
        ax.barh(pos + delta, loadings[:, j], height=.31, label=pcs[j], color=('#436f95', '#bf7745')[j])
    ax.set(yticks=pos, yticklabels=[e.upper() for e in ENV], xlabel='Correlation with PC', xlim=(-1.05, 1.05))
    ax.axvline(0, color=MUTED, lw=.6)
    ax.invert_yaxis()
    ax.legend(ncols=2, fontsize=8)
    ax = axes[1, 1]
    ax.bar(pcs, eigen/eigen.sum()*100, color='#7099aa')
    ax.set(ylabel='Variance explained (%)', title='Explained variance')
    ax.grid(axis='y', alpha=.2)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc='lower center', ncols=3,
               bbox_to_anchor=(.5, .01), fontsize=8)
    heading(fig, 'Environmental PCA', '84 unique proxy locations · Five centered and scaled climate variables · Group majority category')
    fig.tight_layout(rect=(.025, .105, .99, .88), h_pad=1.3)
    save(fig, target, 'Fig2F_environment_pca')
    fig, ax = plt.subplots(figsize=(5.9, 5.15))
    image = ax.imshow(correlation, cmap='RdBu_r', vmin=-1, vmax=1)
    ax.set(xticks=pos, yticks=pos, xticklabels=[e.upper() for e in ENV], yticklabels=[e.upper() for e in ENV])
    for i, j in np.ndindex(correlation.shape):
        v = correlation.iloc[i, j]
        ax.text(j, i, f'{v:.2f}', ha='center', va='center', color='white' if abs(v) > .62 else '#243648')
    fig.colorbar(image, ax=ax, label='Spearman ρ', shrink=.86)
    heading(fig, 'Climate rank correlations', 'One observation per environment group · n = 84')
    fig.subplots_adjust(left=.17, right=.92, bottom=.11, top=.84)
    save(fig, target, 'Fig2C_spearman')
    fig, axes = plt.subplots(2, 3, figsize=large)
    rng = np.random.default_rng(20261202)
    order = [cat for cat in COLORS if dominant.eq(cat).any()]
    for ax, env in zip(axes.flat, ENV):
        for i, cat in enumerate(order):
            vals = x.loc[dominant.eq(cat), env]
            if not len(vals):
                continue
            if len(vals) >= 3 and vals.nunique() > 1:
                violin = ax.violinplot(vals, positions=[i+.15], widths=.36, vert=False, showextrema=False)
                for body in violin['bodies']:
                    body.set_facecolor(COLORS[cat])
                    body.set_alpha(.25)
            ax.scatter(vals, i-.1+rng.uniform(-.08, .08, len(vals)), s=12, color=COLORS[cat], alpha=.72)
            ax.plot(np.quantile(vals, [.25, .75]), [i, i], color=COLORS[cat], lw=3)
        ax.set(xlabel=UNIT[env], title=env.upper(), yticks=range(len(order)),
               yticklabels=[f'{cat} ({sum(dominant.eq(cat))})' for cat in order])
        ax.tick_params(axis='y', labelleft=ax in axes[:, 0])
        ax.grid(axis='x', alpha=.2)
    axes[1, 2].axis('off')
    heading(fig, 'Climate by audited population category', 'Each point is one environment group · Labels give the number of groups · Lines show the IQR')
    fig.tight_layout(rect=(.02, .04, .99, .87), h_pad=1.3)
    save(fig, target, 'Fig2B_stratified')
    fig, ax = plt.subplots(figsize=large)
    world(ax, (-93, 153, -10, 69))
    for cat in dominant.unique():
        points = groups.loc[dominant.eq(cat)]
        ax.scatter(points.lon, points.lat, s=24, color=COLORS.get(cat, MUTED), edgecolor='white',
                   linewidth=.45, label=f'{cat} ({len(points)})', zorder=3)
    ax.legend(loc='lower left', ncols=2, fontsize=8)
    heading(fig, 'Audited categories across environmental locations',
            'A category is assigned when it accounts for more than half of the chickens in a group')
    fig.subplots_adjust(left=.10, right=.97, top=.85, bottom=.12)
    save(fig, target, 'Fig2F_group_coverage')
    fig, ax = plt.subplots(figsize=large)
    base = pd.read_csv(FIGURES.parent / 'final_panel/environment_group_summary.tsv',
                       sep='\t', index_col=0).loc[ENV, 'vif_climate_only']
    positions = np.arange(len(ENV))
    ax.scatter(base, positions, label='Climate only · 84 groups', marker='o', color='#446f8c', s=34)
    for unit, shift, marker in [('group', .16, '^'), ('individual', -.16, 'D')]:
        row = vif[vif.unit.eq(unit) & vif.pc_count.eq(3)].set_index('term').loc[ENV]
        ax.scatter(row.vif, positions+shift, label=f'Climate + PC3 + geography · {unit}',
                   color=('#287d73' if unit == 'group' else '#a76743'), marker=marker, s=33)
    ax.axvline(5, color=MUTED, lw=.8, ls='--')
    ax.set(yticks=positions, yticklabels=[e.upper() for e in ENV], xlabel='Variance inflation factor')
    ax.invert_yaxis()
    ax.grid(axis='x', alpha=.2)
    ax.legend(loc='upper center', bbox_to_anchor=(.5, -.115), ncols=2, fontsize=8)
    heading(fig, 'Climate collinearity in explicit designs', 'Frozen climate inputs and archived pilot PC3 covariates')
    fig.subplots_adjust(left=.13, right=.96, top=.83, bottom=.23)
    save(fig, target, 'Fig2D_design_vif')
    fig, axes = plt.subplots(2, 3, figsize=large)
    for ax, env in zip(axes.flat, ENV):
        ordered = pd.concat([x[env].nsmallest(3), x[env].nlargest(3).sort_values()])
        y = np.arange(len(ordered))
        cats = dominant.loc[ordered.index]
        ax.barh(y, ordered, color=[COLORS[c] for c in cats], alpha=.8)
        ax.set(yticks=y, yticklabels=[f'{g} (n={groups.loc[g, "n_samples"]})' for g in ordered.index],
               xlabel=UNIT[env], title=env.upper())
        ax.invert_yaxis()
        ax.set_xlim(0, ordered.max()*1.10)
        ax.grid(axis='x', alpha=.15)
    ax = axes[-1, -1]
    ax.axis('off')
    ax.legend(handles=[Patch(facecolor=COLORS[cat], alpha=.8, label=cat) for cat in order],
              loc='center left', fontsize=8)
    heading(fig, 'Low and high climate values among sampled groups',
            'Three groups per tail · n is the number of chickens at each representative climate point')
    fig.tight_layout(rect=(.02, .03, .99, .87), h_pad=1.3, w_pad=2)
    save(fig, target, 'Fig2E_extreme_groups')


    validation = out / 'validation'
    validation.mkdir(parents=True, exist_ok=True)
    (validation / 'v2_environment_pca.json').write_text(json.dumps({'status': 'PASS', 'groups': 84, 'blocks': 34,
        'n_variables': len(ENV), 'category_counts': dominant.value_counts().to_dict(),
        'variance_sum': float(eigen.sum())}, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=FIGURES / 'fig2')
    render(parser.parse_args().out)
