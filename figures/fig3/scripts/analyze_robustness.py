"""Compute frozen pilot candidate influence and subgroup sensitivity."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, rankdata
from scipy.spatial import distance

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from figures.shared.contract import ENV, FIGURES, GEA_CLASSIFICATION, PILOT_RESULTS, ROOT
sys.path.insert(0, str(ROOT / 'scripts'))
from partial_rank import partial_rank
from prepare import make_group_frequencies, query_bcf

SCOPE = 'observed_pilot_chr1_1_10mb_1505'
SEED = 3122026
BOOT = 999
KEY = ['locus', 'environment']
PC = [f'PC{i}' for i in range(1, 11)]
CANDIDATES = FIGURES / 'fig4/data/candidate_registry.tsv'
PNL = ROOT / 'final_panel_pilot'


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', **kwargs)


def save(frame, out, name):
    frame.to_csv(out / f'{name}.tsv', sep='\t', index=False, float_format='%.13g')


def rank_fit(frequency, design, cov, indices=None):
    if indices is None:
        indices = np.arange(len(design))
    return partial_rank(frequency.to_numpy()[indices], design[ENV].to_numpy()[indices],
                        cov.to_numpy()[indices], return_diagnostics=True)


def project_groups(source, samples, design):
    pcs = read(source).set_index('sample')
    if not pcs.index.equals(samples.index) or not np.isfinite(pcs[PC].to_numpy()).all():
        raise ValueError(f'PCA projection is misaligned for {source}.')
    return pcs[PC].groupby(samples.group).mean().loc[design.index]


def moran(f, climate, cov, coordinates):
    ok = np.isfinite(f)
    f = f[ok]
    cl = climate[ok]
    co = cov[ok]
    z = coordinates[ok]
    if len(f) < 8 or np.ptp(f) == 0:
        return np.nan
    a = np.column_stack([np.ones(len(f)), co, rankdata(cl)])
    ranks = rankdata(f)
    residuals = ranks - a @ np.linalg.lstsq(a, ranks, rcond=None)[0]
    norms = residuals @ residuals
    if norms <= 1e-14:
        return np.nan
    dd = distance.cdist(z, z)
    np.fill_diagonal(dd, np.inf)
    nn = np.argsort(dd, axis=1, kind='stable')[:, :4]
    w = np.zeros((len(f), len(f)))
    w[np.arange(len(f))[:, None], nn] = 1
    w = np.maximum(w, w.T)
    return len(f) / w.sum() * (residuals @ w @ residuals) / norms


def analyze(out, loco, bcftools):
    out.mkdir(parents=True, exist_ok=True)
    source = json.loads((PNL / 'manifest.json').read_text())['files']['window.gt.bcf']
    bcf = PNL / 'window.gt.bcf'
    if hashlib.sha256(bcf.read_bytes()).hexdigest() != source['sha256']:
        raise ValueError('Pilot BCF differs from frozen manifest.')
    samples = read(ROOT / 'final_panel/samples.tsv').set_index('sample')
    cls = read(GEA_CLASSIFICATION).set_index('sample')
    if not cls.loc[samples.index].group.equals(samples.group):
        raise ValueError('Group assignment differs from reviewed classification.')
    subgroup = samples.loc[cls.loc[samples.index].population_category.eq('Chinese indigenous')]
    candidates = read(CANDIDATES)
    if candidates.duplicated(KEY).any() or len(candidates) != 5:
        raise ValueError('Unexpected prespecified pilot candidate registry.')
    prepared = PILOT_RESULTS / 'prepared'
    sites = read(prepared / 'group_design.tsv', index_col='id')
    all_freq = read(prepared / 'group_frequency_all.tsv.gz', index_col='id')
    catalog = read(prepared / 'marker_catalog.tsv.gz')
    dose, ploidy, actual = query_bcf(bcf, samples.index.tolist(), bcftools)
    cols = ['locus', 'position', 'end', 'record_id', 'ref', 'alt', 'alt_index']
    if not actual[cols].astype(str).equals(catalog[cols].astype(str)) or not all_freq.columns.equals(pd.Index(catalog.locus)):
        raise ValueError('Pilot ALT genotype and catalogue mapping differ.')
    anchors = candidates.merge(catalog, on='locus', suffixes=('_candidate', '_marker'), validate='many_to_one')
    if not (anchors.vcf_pos.eq(anchors.position) & anchors.vcf_end.eq(anchors.end)
            & anchors.alt_candidate.eq(anchors.alt_marker) & anchors.alt_index_candidate.eq(anchors.alt_index_marker)
            & anchors.assembly.eq('GRCg7b') & anchors.record_id_candidate.eq(anchors.record_id_marker)).all():
        raise ValueError('A candidate does not match its locked GRCg7b ALT.')
    np.testing.assert_allclose(make_group_frequencies(dose, ploidy, samples.group.to_numpy(), sites.index, 3),
                               all_freq, atol=1e-10, equal_nan=True)
    groups = subgroup.groupby('group').size()
    local = sites.loc[sites.index.isin(groups[groups.ge(3)].index)].copy()
    within = samples.index.isin(subgroup.index)
    sub_values = make_group_frequencies(dose[within], ploidy[within], subgroup.group.to_numpy(), local.index, 3)
    sub_freq = pd.DataFrame(sub_values, index=local.index, columns=all_freq.columns)
    pc_local = project_groups(loco / 'loco_chinese_indigenous_scores.tsv', subgroup, local)
    pc_loco = project_groups(loco / 'loco_full_scores.tsv', samples, sites)
    pc_wg = project_groups(FIGURES / 'fig1/data/genome_pca/final1505_genome_PC1_PC10.tsv', samples, sites)
    configurations = {
        'pilot_PC3': (all_freq, sites, sites[PC[:3] + ['lon', 'lat']]),
        'genome_PC3': (all_freq, sites, pc_wg[PC[:3]].join(sites[['lon', 'lat']])),
        'LOCO_PC3': (all_freq, sites, pc_loco[PC[:3]].join(sites[['lon', 'lat']])),
        'subgroup_geography': (sub_freq, local, local[['lon', 'lat']]),
        'subgroup_LOCO_PC3': (sub_freq, local, pc_local[PC[:3]].join(local[['lon', 'lat']])),
        'subgroup_LOCO_PC5': (sub_freq, local, pc_local[PC[:5]].join(local[['lon', 'lat']])),
    }
    results = []
    for model, (freq, design, cov) in configurations.items():
        r, p, n, diag = rank_fit(freq, design, cov)
        for i, env in enumerate(ENV):
            tested = np.isfinite(p[:, i])
            q = np.full(len(tested), np.nan)
            if tested.any():
                q[tested] = false_discovery_control(p[tested, i])
            results.append(pd.DataFrame({'locus': freq.columns, 'environment': env, 'model': model,
                'rho': r[:, i], 'nominal_p': p[:, i], 'nominal_bh_q': q, 'n_groups': n,
                'n_blocks': [design.block[np.isfinite(c)].nunique() for c in freq.to_numpy().T],
                'nominal_family_tested': tested.sum(), 'status': diag['reason'][:, i]}))
    results = pd.concat(results, ignore_index=True)
    old = read(PILOT_RESULTS / 'partial_pc3/associations.tsv.gz').set_index(KEY).sort_index()
    fresh = results.query('model == "pilot_PC3"').set_index(KEY).sort_index()
    np.testing.assert_allclose(fresh[['rho', 'nominal_p', 'nominal_bh_q']],
                               old[['rho', 'p', 'q']], atol=1e-12, rtol=1e-9, equal_nan=True)
    target = candidates[KEY].merge(results, on=KEY, validate='one_to_many')
    results.to_csv(out / 'partial_rank_all_models.tsv.gz', sep='\t', index=False, float_format='%.13g',
                   compression={'method': 'gzip', 'mtime': 0})
    group_influence, diagnostics, boot_report, candidate_calls = [], [], [], []
    rng = np.random.default_rng(SEED)
    for model, (freq, design, cov) in configurations.items():
        if model not in ('pilot_PC3', 'genome_PC3', 'LOCO_PC3', 'subgroup_LOCO_PC3'):
            continue
        phi, lam = np.deg2rad(design.lat), np.deg2rad(design.lon)
        sphere = np.column_stack([np.cos(phi) * np.cos(lam), np.cos(phi)*np.sin(lam), np.sin(phi)])
        for locus, env in candidates[KEY].itertuples(index=False, name=None):
            values, climate = freq[[locus]].to_numpy(), design[[env]].to_numpy()
            controls = cov.to_numpy()
            diagnostics.append((locus, env, model, moran(values[:, 0], climate[:, 0], controls, sphere)))
            if model not in ('pilot_PC3', 'subgroup_LOCO_PC3'):
                continue
            blocks = design.block.to_numpy()
            original = target.query('locus == @locus and environment == @env and model == @model').iloc[0].rho
            if model == 'pilot_PC3':
                for unit, labels in [('environment_group', design.index.to_numpy()), ('spatial_block', blocks)]:
                    for label in np.unique(labels):
                        i = labels != label
                        r, p, n = partial_rank(values[i], climate[i], controls[i])
                        group_influence.append((locus, env, unit, label, int((~i).sum()), int(n.item()),
                                                r.item(), r.item()-original, p.item()))
            units = np.unique(blocks)
            indexes = [np.flatnonzero(blocks == b) for b in units]
            bootstrap = []
            for sample in rng.integers(0, len(units), size=(BOOT, len(units))):
                i = np.concatenate([indexes[j] for j in sample])
                if len(np.unique(i)) < controls.shape[1] + 4:
                    continue
                r, _, _ = partial_rank(values[i], climate[i], controls[i])
                if np.isfinite(r.item()):
                    bootstrap.append(r.item())
            bounds = np.quantile(bootstrap, [.025, .975]) if len(bootstrap) > BOOT*.9 else [np.nan] * 2
            boot_report.append((locus, env, model, original, *bounds, len(bootstrap), len(units)))
    for locus, env in candidates[KEY].itertuples(index=False, name=None):
        j = catalog.locus.eq(locus).to_numpy().nonzero()[0][0]
        for label, mask in [('full', np.ones(len(samples), bool)), ('Chinese indigenous', within)]:
            for group in samples.group[mask].unique():
                sel = mask & samples.group.eq(group).to_numpy()
                called = sel & np.isfinite(dose[:, j])
                denom = ploidy[called, j].sum()
                alt_count = dose[called, j].sum()
                candidate_calls.append((locus, env, label, group, sel.sum(), called.sum(), denom, alt_count,
                                        alt_count / denom if denom else np.nan))
    save(target, out, 'candidate_partial_rank')
    save(results.groupby(['model', 'environment', 'status'], as_index=False).size(), out, 'testability')
    save(pd.DataFrame(candidate_calls, columns=KEY + ['cohort', 'group', 'n_individuals', 'n_called',
         'called_ploidy', 'alt_count', 'alt_frequency']), out, 'candidate_callability')
    save(pd.DataFrame(group_influence, columns=KEY + ['omitted_unit', 'omitted_id', 'n_omitted', 'n_groups',
        'rho', 'change_vs_original', 'nominal_p']), out, 'candidate_influence')
    save(pd.DataFrame(diagnostics, columns=KEY + ['model', 'moran_i_4nn']), out, 'spatial_residuals')
    save(pd.DataFrame(boot_report, columns=KEY + ['model', 'rho', 'lo', 'hi', 'n_valid_resamples', 'n_blocks']),
         out, 'candidate_bootstrap')
    coverage = local[ENV + ['lon', 'lat', 'block']].assign(n_subgroup=groups.loc[local.index])
    save(coverage.rename_axis('group').reset_index(), out, 'subgroup_environment_coverage')
    save(pd.DataFrame(pc_local, index=local.index).rename_axis('group').reset_index(), out, 'subgroup_loco_group_pcs')
    for label in ('full', 'chinese_indigenous'):
        for suffix in ('scores.tsv', 'eigen.tsv'):
            f = f'loco_{label}_{suffix}'
            (out / f).write_bytes((loco / f).read_bytes())
    for name in ('loco_receipt.json', 'grcg7b_contigs.tsv', 'grcg7b_alt_identity.json'):
        (out / name).write_bytes((loco / name).read_bytes())
    path = out / 'config_and_validation.json'
    path.write_text(json.dumps({'status': 'PASS', 'scope': SCOPE, 'subgroup_individuals': len(subgroup),
        'subgroup_groups_any': len(groups), 'subgroup_groups_three_or_more': len(local),
        'subgroup_blocks_included': int(local.block.nunique()), 'seed': SEED, 'block_bootstrap_replicates': BOOT,
        'nominal_tests': 'Partial-rank nominal t and BH are descriptive with potential spatial dependence.',
        'influence': 'Five existing Fig. 4 targets selected before this sensitivity rerun; PCs are fixed.',
        'subgroup': 'Independent Chr1-excluded PCA; geographic-only, plus 3 PC and plus 5 PC comparisons.',
        'archived_empty_leave_one': 'Original extension required a partial-rank BH discovery; none qualified.',
                'sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in sorted(out.glob('*.tsv*'))},
    }, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--loco', type=Path, required=True)
    parser.add_argument('--bcftools', default='bcftools')
    args = parser.parse_args()
    analyze(args.out, args.loco, args.bcftools)
