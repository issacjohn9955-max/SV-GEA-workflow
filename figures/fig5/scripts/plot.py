"""Render observed spatial model diagnostics and verified archive comparisons."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd

from analyze import FIGURES, KEYS, MODELS, PAIRS, PILOT_RESULTS, ROOT, read, sha, summarize, write
from shared.contract import CLIMATE, ENV, POPULATION, UNIT
from shared.v2 import MUTED, heading, save, world

LABELS = dict(zip(MODELS, ('Training mean', 'Geography', 'SV', 'Geography + SV', 'SV PCA',
                          'Geography + PCA', 'Geography + PCA + SV')))
SCOPE = 'Observed Chr1:1–10 Mb pilot · Environment groups weighted equally'
FOCUS = 'geography_sv'
ARCHIVE = FIGURES / 'fig5/data/archive'
CATS = POPULATION | {'Mixed': '#687781'}
SCHEMES = {'canonical': 'Original 5° blocks', 'buffer': '250 km buffer',
           'coarse_grid': '10° blocks', 'longitude_region': 'Longitude bands',
           'population': 'Population-category holdout'}


def forest_archive(canonical):
    fingerprint = json.loads((ARCHIVE / 'extended_fingerprint.json').read_text())
    check = json.loads((ARCHIVE / 'forest_checkpoint.json').read_text())['predictions.tsv']
    fpath = ARCHIVE / 'forest_predictions.tsv'
    hashes = [fingerprint['parent']['prepared'] == sha(PILOT_RESULTS / 'prepared/checkpoint.json'),
              sha(fpath) == check['sha256'], fpath.stat().st_size == check['bytes'],
              fingerprint['code']['run.py'] == sha(ROOT / 'extended/run.py')]
    if not all(hashes):
        raise ValueError('Random forest archive provenance mismatch.')
    archive = read(fpath)
    ref = canonical[canonical.model.isin(archive.model.unique())]
    ref = ref.set_index(KEYS).sort_index()
    archive = archive.set_index(KEYS).sort_index()
    if not ref.index.equals(archive.index):
        raise ValueError('Random forest archive and ridge comparison have different held-out groups.')
    np.testing.assert_allclose(ref.truth, archive.truth, atol=1e-11)
    rows = archive.reset_index()
    rows['model'] = 'rf_' + rows.model
    metrics = summarize(pd.concat([rows, canonical[canonical.model.eq('mean')]]))
    return metrics[metrics.model.str.startswith('rf_')]


def design(sites, large):
    fig, axes = plt.subplots(2, 2, figsize=large, gridspec_kw={'height_ratios': [1.1, 1]})
    example = sites.block.value_counts().sort_index().idxmax()
    held = sites.block.eq(example)
    for ax, bounds, title in zip(axes[0], [(-180, 180, -55, 78), (73, 137, 16, 55)],
                                 ['All proxy locations', 'East Asian concentration']):
        world(ax, bounds)
        for name in sites.block.unique():
            xi, yi = (int(x) for x in name[1:].split('_'))
            x, y = xi * 5 - 180, yi * 5 - 90
            color = '#a14628' if name == example else '#527b91'
            ax.add_patch(Rectangle((x, y), 5, 5, facecolor=color, edgecolor=color, alpha=.21, lw=.65))
        ax.scatter(sites.lon[~held], sites.lat[~held], s=21, color='#396780', edgecolor='white', lw=.4,
                   label=f'Outer training ({sum(~held)})', zorder=3)
        ax.scatter(sites.lon[held], sites.lat[held], s=31, color='#a14628', edgecolor='white', lw=.45,
                   label=f'Held out ({sum(held)})', zorder=4)
        ax.set_title(title)
    axes[0, 0].legend(loc='lower left', fontsize=8)
    ax = axes[1, 0]
    count = sites.block.value_counts().sort_values()
    ax.barh(np.arange(len(count)), count, color=np.where(count.index == example, '#a14628', '#7d9aab'), height=.76)
    ax.set(xlabel='Environment groups per block', ylabel='34 spatial blocks', yticks=[], title='Unequal block sizes')
    ax.grid(axis='x', alpha=.18)
    ax = axes[1, 1]
    ax.axis('off')
    for y, label in [(0.88, 'Hold out one spatial block'), (.64, 'Tune within the remaining blocks'),
                     (.40, 'Refit preprocessing and model on outer training groups'),
                     (.16, 'Predict the held-out environment groups')]:
        ax.text(.5, y, label, ha='center', va='center', transform=ax.transAxes,
                bbox={'boxstyle': 'round,pad=.45', 'facecolor': '#eaf1f4', 'edgecolor': 'none'}, fontsize=9)
        if y > .2:
            ax.annotate('', (.5, y-.17), (.5, y-.07), xycoords=ax.transAxes,
                        arrowprops={'arrowstyle': '->', 'color': MUTED, 'lw': .9})
    heading(fig, 'Spatially nested cross-validation', f'84 environment groups · 34 occupied 5° blocks · Example holdout {example}')
    fig.tight_layout(rect=(.025, .045, .985, .88), h_pad=1.1)
    return fig


def performance(metrics, forest, large):
    fig, axes = plt.subplots(2, 3, figsize=large, sharey=True)
    for ax, env in zip(axes.flat, ENV):
        main = metrics[metrics.environment.eq(env)].set_index('model').loc[list(MODELS)]
        rf = forest[forest.environment.eq(env)].set_index('model')
        y = np.arange(len(MODELS))
        ax.axvline(0, color=MUTED, lw=.6)
        ax.barh(y, main.skill_vs_mean, color=[CLIMATE[env] if m == FOCUS else '#a6bbc7' for m in MODELS], height=.55)
        for model in ('geography', 'sv', FOCUS):
            ax.plot(rf.loc[f'rf_{model}', 'skill_vs_mean'], y[MODELS.index(model)], 'D', ms=4.7,
                    mec='#333a42', mfc='white')
        ax.set(title=env.upper(), xlabel='Skill vs training mean', yticks=y,
               yticklabels=[LABELS[m] for m in MODELS], ylim=(len(MODELS)-.4, -.6))
        ax.grid(axis='x', alpha=.18)
    ax = axes[1, 2]
    ax.axis('off')
    forest_marker, = ax.plot([], [], 'D', mec='#333a42', mfc='white', label='Archived random forest')
    ax.legend(handles=[Patch(facecolor='#a6bbc7', label='Ridge or training mean'), forest_marker],
              loc='center left')
    heading(fig, 'Prediction skill by climate variable', SCOPE + ' · Same 84 held-out groups for every model')
    fig.tight_layout(rect=(.025, .025, .99, .88))
    return fig


def observed_plot(rows, sites, metrics, large):
    fig, axes = plt.subplots(2, 3, figsize=large)
    for ax, env in zip(axes.flat, ENV):
        data = rows[rows.environment.eq(env)].merge(sites[['group', 'population']], on='group')
        metric = metrics.query('environment == @env and model == @FOCUS').iloc[0]
        lo, hi = np.min(data[['truth', 'prediction']].to_numpy()), np.max(data[['truth', 'prediction']].to_numpy())
        pad = (hi-lo)*.045
        ax.plot([lo-pad, hi+pad], [lo-pad, hi+pad], '--', color='#9aa5af', lw=.8, zorder=1)
        for category, group in data.groupby('population'):
            ax.scatter(group.truth, group.prediction, c=CATS[category], s=23, alpha=.77, edgecolor='white',
                       linewidth=.35, label=category, zorder=2)
        ax.set(xlim=(lo-pad, hi+pad), ylim=(lo-pad, hi+pad), xlabel=f'Observed ({UNIT[env]})',
               ylabel=f'OOF predicted ({UNIT[env]})', title=f'{env.upper()}   ·   R² {metric.pooled_r2:.2f}')
        ax.text(.055, .91, f'n = {len(data)} · MAE {metric.mae:.3g}', transform=ax.transAxes, fontsize=8)
    axes.flat[-1].axis('off')
    axes.flat[-1].legend(*axes.flat[0].get_legend_handles_labels(), loc='center left')
    heading(fig, 'Observed and held-out climate', SCOPE + ' · Geography + SV ridge')
    fig.tight_layout(rect=(.025, .02, .99, .88), h_pad=1)
    return fig


def incremental(delta, large):
    fig, ax = plt.subplots(figsize=large)
    data = delta[delta.metric.eq('relative_mae_pct')]
    zeros = np.arange(len(PAIRS))[::-1]
    all_edges = data[['lo', 'hi']].to_numpy()
    lim = max(abs(all_edges.min()), abs(all_edges.max())) * 1.10
    ax.axvline(0, color='#778894', lw=.9)
    for i, env in enumerate(ENV):
        vals = data[data.environment.eq(env)].set_index(['model', 'reference']).loc[list(PAIRS)]
        x = vals.estimate.to_numpy()
        y = zeros + (2-i)*.135
        ax.hlines(y, vals.lo, vals.hi, color=CLIMATE[env], lw=1.15)
        ax.scatter(x, y, s=26, color=CLIMATE[env], label=env.upper(), zorder=3)
    ax.set(xlim=(-lim, lim), ylim=(-.55, len(PAIRS)-.45), yticks=zeros,
           yticklabels=[f'{LABELS[m]}\nvs {LABELS[b]}' for m, b in PAIRS],
           xlabel='Relative reduction in MAE (%)  ·  positive favors first model')
    ax.grid(axis='x', alpha=.19)
    ax.legend(loc='upper center', bbox_to_anchor=(.5, -.13), ncols=5)
    heading(fig, 'Incremental value on paired held-out groups', '84 groups, 34 blocks per contrast · 95% spatial-block bootstrap intervals')
    fig.subplots_adjust(left=.25, right=.96, top=.83, bottom=.24)
    return fig


def residual_maps(rows, sites, large):
    fig, axes = plt.subplots(3, 2, figsize=large)
    for ax, env in zip(axes.flat, ENV):
        group = rows[rows.environment.eq(env)].merge(sites[['group', 'lon', 'lat']], on='group')
        residual = group.truth - group.prediction
        limit = max(np.abs(residual))
        world(ax)
        image = ax.scatter(group.lon, group.lat, c=residual, cmap='RdBu_r',
                           norm=TwoSlopeNorm(0, -limit, limit), edgecolor='#5b626d', lw=.28, s=21)
        ax.set_title(env.upper())
        ax.set_xticks([-120, 0, 120])
        ax.set_yticks([0, 60])
        ax.set_xlabel('')
        ax.set_ylabel('')
        fig.colorbar(image, ax=ax, orientation='vertical', shrink=.67, label=UNIT[env])
    axes.flat[-1].axis('off')
    heading(fig, 'Geography + SV spatial residuals', 'Observed minus held-out prediction · Symmetric color scales within each climate variable')
    fig.tight_layout(rect=(.025, .03, .99, .88), h_pad=.85)
    return fig


def block_heatmap(block, large):
    fig, ax = plt.subplots(figsize=large)
    heat = block.pivot(index='block', columns='environment', values='std_mae')[ENV]
    counts = block.drop_duplicates('block').set_index('block').n_groups.loc[heat.index]
    order = np.arange(len(heat))
    img = ax.imshow(heat.T, cmap='YlOrBr', aspect='auto', norm=Normalize(0, heat.to_numpy().max()))
    ax.set(xticks=order, xticklabels=heat.index, yticks=np.arange(len(ENV)), yticklabels=[e.upper() for e in ENV])
    ax.tick_params(axis='x', labelrotation=90, labelsize=7)
    top = ax.secondary_xaxis('top')
    top.set(xticks=order, xticklabels=counts.to_numpy())
    top.set_xlabel('Held-out groups per block')
    top.tick_params(labelsize=7)
    fig.colorbar(img, ax=ax, label='MAE / observed climate SD', shrink=.80)
    heading(fig, 'Error by held-out spatial block', 'Geography + SV ridge · Group-weighted OOF errors')
    fig.subplots_adjust(left=.11, right=.96, top=.72, bottom=.24)
    return fig


def selection(stable, large):
    fig, ax = plt.subplots(figsize=large)
    bins = stable.selected_folds.value_counts().reindex(range(35), fill_value=0)
    ax.bar(bins.index, bins, color='#557d94', width=.8)
    ax.set(xlabel='Outer training folds in which the ALT was retained', ylabel='Pilot ALT columns',
           xticks=[0, 5, 10, 15, 20, 25, 30, 34], yscale='symlog', xlim=(-1, 35))
    ax.grid(axis='y', alpha=.2)
    heading(fig, 'ALT eligibility across training folds', 'Unsupervised callability and variance rules · 34 outer folds')
    fig.subplots_adjust(left=.12, right=.96, top=.83, bottom=.16)
    return fig


def sensitivity_plot(metrics, large):
    fig, ax = plt.subplots(figsize=large)
    data = metrics.query('model == @FOCUS').pivot(index='scheme', columns='environment', values='skill_vs_mean')
    n = metrics.query('model == @FOCUS and environment == "bio3"').set_index('scheme').n_groups
    data = data.loc[list(SCHEMES), ENV]
    limit = np.abs(data.to_numpy()).max()
    heat = ax.imshow(data, cmap='RdBu', vmin=-limit, vmax=limit, aspect='auto')
    ax.set(xticks=range(len(ENV)), xticklabels=[e.upper() for e in ENV],
           yticks=range(len(SCHEMES)), yticklabels=[f'{name} · n={n.loc[key]}' for key, name in SCHEMES.items()])
    for i, j in np.ndindex(data.shape):
        v = data.iloc[i, j]
        ax.text(j, i, f'{v:.2f}', ha='center', va='center', color='white' if abs(v) > .65*limit else '#243648')
    fig.colorbar(heat, ax=ax, label='Skill vs training mean', shrink=.82)
    heading(fig, 'Spatial and population holdout sensitivity',
            'Geography + SV ridge · Rows use different sets of held-out groups when training support is insufficient')
    fig.subplots_adjust(left=.26, right=.985, top=.82, bottom=.12)
    return fig


def render(data, out):
    sites = read(data / 'groups.tsv')
    oof = read(data / 'predictions.tsv').query('scheme == "canonical"')
    all_metrics = read(data / 'metrics.tsv')
    metrics = all_metrics.query('scheme == "canonical"')
    deltas = read(data / 'paired_metrics.tsv')
    stable = read(data / 'stability.tsv')
    forest = forest_archive(oof)
    plot_data = out / 'derived'
    plot_data.mkdir(exist_ok=True, parents=True)
    write(forest, plot_data / 'forest_metrics.tsv')
    rows = oof[oof.model.eq(FOCUS)].copy()
    rows['residual'] = rows.truth - rows.prediction
    block = rows.assign(abs_error=rows.residual.abs()).groupby(['holdout', 'environment'], as_index=False).agg(
        n_groups=('group', 'size'), mae=('abs_error', 'mean'), mean_residual=('residual', 'mean'))
    sd = rows.groupby('environment').truth.std(ddof=0)
    block['std_mae'] = block.mae / block.environment.map(sd)
    block = block.rename(columns={'holdout': 'block'})
    write(block, plot_data / 'block_errors.tsv')
    large = (10.8, 7.15)
    compact = (9.6, 5.1)
    folder = out / 'output' / 'paper'
    for stem, panel in (
        ('Fig5A_spatial_design', design(sites, large)),
        ('Fig5B_performance', performance(metrics, forest, large)),
        ('Fig5C_oof', observed_plot(rows, sites, metrics, large)),
        ('Fig5D_incremental_value', incremental(deltas, compact)),
        ('Fig5E_residual_maps', residual_maps(rows, sites, large)),
        ('Fig5E_block_errors', block_heatmap(block, compact)),
        ('Fig5E_holdout_sensitivity', sensitivity_plot(all_metrics, compact)),
        ('Fig5F_eligibility', selection(stable, compact)),
    ):
        save(panel, folder, stem)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=FIGURES / 'fig5/data')
    parser.add_argument('--out', type=Path, default=FIGURES / 'fig5')
    args = parser.parse_args()
    render(args.data, args.out)
