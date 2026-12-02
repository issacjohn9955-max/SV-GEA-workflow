"""Render the pilot candidate matrix, subgroup sensitivity and individual scans."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from plot_pilot import tested, verified_run
from analyze_robustness import KEY, read, save as tabulate
from figures.shared.contract import CLIMATE, ENV, FIGURES
from figures.shared.v2 import MUTED, heading, save

SCOPE = 'Observed Chr1:1–10 Mb pilot · 1,505 chickens'
STATUS = {'Pass': '#237b72', 'Fail': '#d7b2a4', 'Untested': '#e6e8ec',
          'Not applicable': '#a6acb4', 'Insufficient': '#ecd07f'}


def q_state(q):
    return 'Untested' if not np.isfinite(q) else 'Pass' if q <= .05 else 'Fail'


def candidate_matrix(path, data, candidates):
    ext = read(FIGURES / 'fig4/data/extended_lfmm.tsv').set_index(KEY + ['model'])
    groups = read(path / 'candidate_partial_rank.tsv')
    influence = read(path / 'candidate_influence.tsv')
    boot = read(path / 'candidate_bootstrap.tsv')
    rows = []
    for c in candidates.itertuples():
        key = (c.locus, c.environment)
        values = groups[(groups.locus.eq(key[0])) & (groups.environment.eq(key[1]))].set_index('model')
        ref = values.loc['pilot_PC3']
        sub = values.loc['subgroup_LOCO_PC3']
        r = influence[(influence.locus.eq(key[0])) & (influence.environment.eq(key[1]))]
        same = bool(c.same_beta_sign)
        panels = [(f'LFMM PC{i}', q_state(q), beta, q, 'BH q') for i, q, beta in [
            (3, c.lfmm_pc3_q, c.lfmm_pc3_beta), (5, c.lfmm_pc5_q, c.lfmm_pc5_beta),
            (10, c.lfmm_pc10_q, c.lfmm_pc10_beta)]]
        for k in (3, 10, 5):
            model = f'Joint K={k}' if k != 5 else f'Single {c.environment.upper()} K=5'
            lookup = (*key, model)
            if lookup in ext.index:
                e = ext.loc[lookup]
                panels.append(('Single K=5' if k == 5 else model, q_state(e.q), e.beta, e.q, 'BH q'))
            else:
                panels.append(('Single K=5' if k == 5 else model, 'Untested', np.nan, np.nan, 'BH q'))
        for i in (3, 5, 10):
            q = getattr(c, f'partial_pc{i}_q')
            rho = getattr(c, f'partial_pc{i}_rho')
            panels.append((f'Rank PC{i}', q_state(q), rho, q, 'BH q'))
        catalog = read(FIGURES / 'fig4/data/rda_global.tsv')
        rda_p = catalog.loc[catalog.pc_count.eq(3), 'global_p'].item()
        panels += [
            ('RDA locus', 'Not applicable', np.nan, rda_p, 'Blocked joint global P; gate closed'),
            ('LFMM PC sign', 'Pass' if same else 'Fail', np.sign(c.lfmm_pc3_beta), np.nan,
             'Identical direction across PC3/5/10'),
            ('Subgroup sign', 'Insufficient' if sub.n_blocks < 8 or not np.isfinite(sub.rho) or not np.isfinite(ref.rho)
             else 'Pass' if np.sign(sub.rho) == np.sign(ref.rho) else 'Fail', sub.rho, sub.nominal_bh_q,
             'Subgroup LOCO PC3 vs full local PC3 direction; descriptive'),
        ]
        for label, unit in [('Drop group', 'environment_group'), ('Drop block', 'spatial_block')]:
            series = r.loc[r.omitted_unit.eq(unit), 'rho']
            sign = 'Insufficient' if series.isna().any() or len(series) == 0 else (
                    'Pass' if (np.sign(series) == np.sign(ref.rho)).all() else 'Fail')
            panels.append((label, sign, float(series.abs().min()), np.nan,
                           'Sign retained after every omission; minimum absolute rho'))
        for panel, status, effect, p, rule in panels:
            rows.append((*key, panel, status, effect, p, rule))
    matrix = pd.DataFrame(rows, columns=KEY + ['evidence', 'status', 'effect', 'p_or_q', 'rule'])
    tabulate(matrix, data, 'candidate_evidence_matrix')
    return matrix, boot, groups


def render(out, data):
    out.mkdir(exist_ok=True, parents=True)
    derived = out / 'data/v2'
    derived.mkdir(exist_ok=True, parents=True)
    candidates = read(FIGURES / 'fig4/data/candidate_registry.tsv')
    matrix, boot, rank = candidate_matrix(data, derived, candidates)
    run = verified_run()
    lfmm = tested(run, 'lfmm')
    scan = lfmm.merge(run.coord, on='locus', validate='many_to_one')
    with np.errstate(divide='ignore'):
        scan['score'] = -np.log10(scan.p_gc.clip(lower=np.finfo(float).tiny))
    keys = candidates.locus + " × " + candidates.environment.str.upper()
    evidence_order = matrix.evidence.unique().tolist()
    codes = matrix.status.map({k: i for i, k in enumerate(STATUS)}).to_numpy().reshape(len(keys), -1)
    qq = pd.concat([run.read(f'lfmm_pc{i}/diagnostics.tsv') for i in (3, 5, 10)])
    tabulate(qq, derived, 'lfmm_pc_calibration')
    folder = out / 'output/v2' / 'paper'
    large = (11, 6.6)
    for env in ENV:
        fig, ax = plt.subplots(figsize=(7.7, 4.8))
        rows = scan[scan.environment.eq(env)]
        hist = rows[rows.q.gt(.05)]
        hit = rows[rows.q.le(.05)]
        ax.scatter(hist.x, hist.score, color='#89949c', s=10, alpha=.55, linewidth=0)
        ax.scatter(hit.x, hit.score, color=CLIMATE[env], edgecolor=MUTED, linewidth=.35, s=27, zorder=3)
        named = hit.merge(candidates[KEY + ['order']], on=KEY, validate='one_to_one')
        for i, row in enumerate(named.itertuples()):
            ax.annotate(str(row.order), (row.x, row.score), xytext=(10 if row.x < 5 else -12, 10+i*9),
                        textcoords='offset points', ha='center', weight='bold', fontsize=8,
                        arrowprops={'arrowstyle': '-', 'color': MUTED, 'lw': .55})
        ax.set(xlabel='Chr1 VCF anchor (Mb)', ylabel='−log₁₀ calibrated P',
               xlim=(0, 10), ylim=(0, scan.score.max()*1.19))
        ax.grid(axis='y', alpha=.2)
        heading(fig, f'{env.upper()} · LFMM2 pilot scan',
                f'PC3 · K = 5 · {len(hit)} of {len(rows)} ALT tests pass BH q ≤ 0.05')
        fig.subplots_adjust(left=.12, right=.96, top=.83, bottom=.15)
        save(fig, folder, f'Fig3B_{env.upper()}')
    fig, ax = plt.subplots(figsize=large)
    ax.imshow(codes, aspect='auto', cmap=ListedColormap(list(STATUS.values())),
              vmin=-.5, vmax=len(STATUS)-.5)
    ax.set(yticks=range(len(keys)), yticklabels=keys, xticks=range(len(evidence_order)), xticklabels=evidence_order)
    ax.tick_params(axis='x', labelrotation=43)
    for cell in ax.get_xticklabels():
        cell.set_ha('right')
    ax.set_xticks(np.arange(-.5, len(evidence_order), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(keys), 1), minor=True)
    ax.grid(which='minor', color='white', linewidth=1.2)
    ax.tick_params(which='minor', bottom=False, left=False)
    fig.legend(handles=[Patch(facecolor=v, label=k) for k, v in STATUS.items()], loc='lower center',
               ncols=len(STATUS), bbox_to_anchor=(.5, .035))
    heading(fig, 'Candidate evidence across pilot specifications',
            'The five registered ALT–environment combinations · Column-specific rules in the evidence table')
    fig.subplots_adjust(left=.22, right=.985, top=.83, bottom=.24)
    save(fig, folder, 'Fig3H_candidate_evidence')
    fig, ax = plt.subplots(figsize=large)
    models = ['pilot_PC3', 'genome_PC3', 'LOCO_PC3', 'subgroup_LOCO_PC3']
    labels = ['Full cohort · local PC3', 'Full cohort · genome PC3', 'Full cohort · Chr1-excluded PC3',
              'Chinese indigenous · separately fitted Chr1-excluded PC3']
    positions = np.arange(len(keys))[::-1]
    for i, (model, label) in enumerate(zip(models, labels)):
        left = candidates[KEY].merge(rank[rank.model.eq(model)], on=KEY).merge(
            boot[boot.model.eq(model)][KEY + ['lo','hi']], on=KEY, how='left')
        y = positions + (.27 - i*.18)
        color = ('#245b76', '#6c8492', '#9c705a', '#218173')[i]
        ax.hlines(y, left.lo, left.hi, color=color, lw=1.2)
        ax.scatter(left.rho, y, s=26, color=color, label=label, zorder=3)
        if model in ('pilot_PC3', 'subgroup_LOCO_PC3'):
            for x, yy, n in zip(left.rho, y, left.n_groups):
                ax.annotate(f'n={n}', (x, yy), xytext=(5, 0), va='center', fontsize=7,
                            textcoords='offset points')
    ax.axvline(0, lw=.7, color=MUTED)
    ax.set(yticks=positions, yticklabels=keys, xlim=(-1, 1), ylim=(-.58, len(keys)-.42),
           xlabel='Partial rank ρ')
    ax.grid(axis='x', alpha=.18)
    heading(fig, 'Candidate sensitivity to population and structure adjustment',
            'Group-level estimates · 95% block-bootstrap intervals for the local and subgroup fits')
    ax.legend(loc='upper center', bbox_to_anchor=(.49, -.12), ncols=2, fontsize=8)
    fig.subplots_adjust(left=.23, right=.985, top=.83, bottom=.22)
    save(fig, folder, 'Fig3I_subgroup_sensitivity')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=FIGURES / 'fig3')
    parser.add_argument('--data', type=Path, default=FIGURES / 'fig3/data/v2')
    args = parser.parse_args()
    render(args.out, args.data)
