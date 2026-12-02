"""Replay the observed pilot and fit spatially nested SV-frequency models."""
import argparse
from datetime import datetime
import gzip
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.linalg import eigh
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut

FIGURES = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(FIGURES), str(FIGURES.parent / 'scripts')]
from shared.contract import FROZEN_GROUPS, GEA_CLASSIFICATION, PILOT_RESULTS, ROOT
from ml_predict import MODELS as LEGACY, standardize, linear_kernel, ridge

EXTENDED = ('pca', 'geography_pca', 'geography_pca_sv')
MODELS = LEGACY + EXTENDED
PAIRS = (('geography_sv', 'geography'), ('sv', 'pca'),
         ('geography_sv', 'geography_pca'), ('geography_pca_sv', 'geography_pca'))
KEYS = ['group', 'holdout', 'environment', 'model']
CONFIG = FIGURES / 'fig5/config.json'


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', **kwargs)


def write(frame, path):
    frame.to_csv(path, sep='\t', index=False, float_format='%.15g')


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def population_by_group():
    samples = read(ROOT / 'final_panel/samples.tsv')
    classes = read(GEA_CLASSIFICATION)
    if len(samples) != 1505 or samples['sample'].duplicated().any() or classes['sample'].duplicated().any():
        raise ValueError('Invalid frozen sample roster or classification.')
    if set(samples['sample']) != set(classes['sample']):
        raise ValueError('Frozen and classified sample IDs differ.')
    return pd.crosstab(classes.group, classes.population_category)


def observed():
    prepared = PILOT_RESULTS / 'prepared'
    settings = json.loads((prepared / 'settings.json').read_text())
    if settings['panel_id'] != 'chicken_sv_gea_1505_chr1_10mb_20261202' or settings['kind'] != 'observed':
        raise ValueError('Fig. 5 requires the observed 1,505-chicken pilot.')
    files = json.loads((prepared / 'checkpoint.json').read_text())['files']
    for name in ('group_design.tsv', 'group_frequency_all.tsv.gz', 'settings.json', 'marker_catalog.tsv.gz'):
        if sha(prepared / name) != files[name]['sha256']:
            raise ValueError(f'Pilot checksum mismatch for {name}.')
    sites = read(prepared / 'group_design.tsv', index_col='id')
    freq = read(prepared / 'group_frequency_all.tsv.gz', index_col='id')
    catalog = read(prepared / 'marker_catalog.tsv.gz')
    frozen = read(FROZEN_GROUPS, index_col='group').loc[sites.index]
    n = len(sites)
    if (n != 84 or sites.block.nunique() != 34 or not sites.index.is_unique
            or not sites.index.equals(freq.index) or not freq.columns.is_unique
            or not freq.columns.equals(pd.Index(catalog.locus))
            or not (catalog.chrom.astype(str).eq('1') & catalog.position.between(1, 10_000_000)).all()):
        raise ValueError('Invalid site, block or ALT mapping.')
    variables = settings['environments']
    numeric = ['lon', 'lat'] + variables
    np.testing.assert_allclose(sites[numeric], frozen[numeric], rtol=1e-10)
    counts = population_by_group().reindex(sites.index)
    if (not sites.block.equals(frozen.set_axis(sites.index).block)
            or not np.array_equal(counts.sum(axis=1), sites.n_individuals)
            or not np.array_equal(frozen.n_samples, sites.n_individuals)):
        raise ValueError('Frozen group metadata differ from pilot inputs.')
    values = freq.to_numpy()
    if np.isinf(values).any() or not np.all((values[np.isfinite(values)] >= 0) & (values[np.isfinite(values)] <= 1)):
        raise ValueError('Invalid ALT frequencies.')
    return sites, freq, counts, settings


def pairwise_distance(sites):
    phi = np.deg2rad(sites.lat.to_numpy())
    lam = np.deg2rad(sites.lon.to_numpy())
    h = np.sin((phi[:, None] - phi) / 2)**2
    h += np.cos(phi[:, None]) * np.cos(phi) * np.sin((lam[:, None] - lam) / 2)**2
    return 6371.0088 * 2 * np.arcsin(np.sqrt(h.clip(0, 1)))


def prepare_fold(geo, sv, tr, te, opt, ranks):
    ga, gb, _ = standardize(geo, tr, te, 1, geo.shape[1])
    a, b, keep = standardize(sv, tr, te, opt['min_train_group_fraction'], opt['marker_cap'])
    g = linear_kernel(ga, gb)
    s = linear_kernel(a, b)
    gram = s[0]
    values, vectors = eigh(gram, subset_by_index=(len(tr) - max(ranks), len(tr) - 1))
    values, vectors = values[::-1], vectors[:, ::-1]
    if values[-1] <= values[0] * 1e-12:
        raise ValueError('Training PCA rank insufficient for requested PC configurations.')
    # Orient by the largest absolute training score for a reproducible audit.
    vectors *= np.sign(vectors[np.abs(vectors).argmax(axis=0), np.arange(len(values))])
    train_pc = vectors * np.sqrt(values)
    test_pc = (s[1] @ vectors) / np.sqrt(values)
    matrices = {'geography': {0: g}, 'sv': {0: s},
                'geography_sv': {0: tuple((x + z) / 2 for x, z in zip(g, s))}}
    matrices.update({model: {} for model in EXTENDED})
    for k in ranks:
        x, z = train_pc[:, :k], test_pc[:, :k]
        trace_mean = np.square(x).sum() / len(x)
        p = (x @ x.T / trace_mean, z @ x.T / trace_mean)
        matrices['pca'][k] = p
        matrices['geography_pca'][k] = tuple((x + y) / 2 for x, y in zip(g, p))
        matrices['geography_pca_sv'][k] = tuple((x + y + z) / 3 for x, y, z in zip(g, p, s))
    audit = {'train': tr.tolist(), 'assessment': te.tolist(), 'alt_indices': keep.tolist(),
             'pca_eigenvalues_kernel': values.tolist(),
             'train_pca_scores_kernel': train_pc.tolist(), 'assessment_pca_scores_kernel': test_pc.tolist()}
    return matrices, audit


def splits(strata, blocks, distances, buffer):
    for tr, te in LeaveOneGroupOut().split(strata, groups=strata):
        if buffer:
            tr = tr[distances[np.ix_(tr, te)].min(axis=1) > buffer]
        # Sensitivity strata can split a canonical block. Exclude shared blocks.
        tr = tr[~np.isin(blocks[tr], blocks[te])]
        yield str(strata[te[0]]), tr, te


def fit_fold(geo, sv, y, tr, te, blocks, distances, buffer, opt, cfg):
    inner = min(opt['inner_folds'], len(set(blocks[tr])))
    if inner < cfg['min_train_blocks'] - 1 or len(tr) < cfg['min_train_groups']:
        raise ValueError('Insufficient outer training support.')
    ranks = cfg['pca_components']
    alphas = opt['alphas']
    options = {m: [(k, a) for k in (ranks if m in EXTENDED else [0]) for a in alphas]
               for m in MODELS[1:]}
    error = {m: np.zeros((len(v), y.shape[1])) for m, v in options.items()}
    audits = []
    for it, iv in GroupKFold(inner).split(tr, groups=blocks[tr]):
        a, b = tr[it], tr[iv]
        if buffer:
            a = a[distances[np.ix_(a, b)].min(axis=1) > buffer]
        if len(a) < cfg['min_train_groups'] or len(set(blocks[a])) < cfg['min_train_blocks']:
            raise ValueError('Insufficient inner training support.')
        if np.any(np.ptp(y[a], axis=0) <= 0):
            raise ValueError('Constant training climate target.')
        kernels, audit = prepare_fold(geo, sv, a, b, opt, ranks)
        scores = []
        for m, settings in options.items():
            for j, (k, penalty) in enumerate(settings):
                pred = ridge(kernels[m][k], y[a], penalty)
                error[m][j] += np.abs(y[b] - pred).sum(axis=0)
                scores.append({'model': m, 'n_pcs': k, 'alpha': penalty, 'prediction': pred.tolist()})
        audit['validation_predictions'] = scores
        audits.append(audit)
    kernels, outer_audit = prepare_fold(geo, sv, tr, te, opt, ranks)
    predictions = {'mean': (np.tile(y[tr].mean(axis=0), (len(te), 1)), [(0, None)] * y.shape[1])}
    for m, settings in options.items():
        selected = [settings[i] for i in error[m].argmin(axis=0)]
        values = [ridge(kernels[m][k], y[tr, j], penalty) for j, (k, penalty) in enumerate(selected)]
        predictions[m] = np.column_stack(values), selected
    return predictions, {'outer': outer_audit, 'inner': audits}


def summarize(oof):
    rows = []
    for env, sub in oof.groupby('environment', sort=False):
        reference = sub[sub.model.eq('mean')].set_index('group')
        for model, group in sub.groupby('model', sort=False):
            base = reference.loc[group.group]
            err = group.truth - group.prediction
            mse = err.pow(2).mean()
            var = group.truth.var(ddof=0)
            base_mse = (base.truth - base.prediction).pow(2).mean()
            rows.append((env, model, len(group), err.abs().mean(), np.sqrt(mse),
                         1 - mse / var if var > 0 else np.nan,
                         1 - mse / base_mse if base_mse > 0 else np.nan))
    return pd.DataFrame(rows, columns=['environment', 'model', 'n_groups', 'mae', 'rmse',
                                       'pooled_r2', 'skill_vs_mean'])


def paired(oof, sites, cfg):
    standard = oof.pivot(index=['group', 'environment'], columns='model', values='prediction')
    standard['truth'] = oof.drop_duplicates(['group', 'environment']).set_index(['group', 'environment']).truth
    rng = np.random.default_rng(cfg['bootstrap_seed'])
    unique_blocks = np.unique(sites.block)
    counts = rng.multinomial(len(unique_blocks), np.repeat(1 / len(unique_blocks), len(unique_blocks)),
                             cfg['bootstrap_replicates'])
    individual, estimates = [], []
    for env in oof.environment.unique():
        points = standard.xs(env, level='environment').loc[sites.index]
        for new, base in PAIRS:
            a, b = (points[new] - points.truth).abs(), (points[base] - points.truth).abs()
            errors = pd.DataFrame({'group': sites.index, 'block': sites.block.to_numpy(), 'model': new,
                                   'reference': base, 'environment': env, 'ae_model': a.to_numpy(),
                                   'ae_reference': b.to_numpy(), 'delta_ae': (b - a).to_numpy()})
            individual.append(errors)
            sums = np.column_stack([a, b, a**2, b**2, np.ones(len(a))])
            grouped = pd.DataFrame(sums).groupby(sites.block.to_numpy()).sum().loc[unique_blocks].to_numpy()
            aggregate = np.vstack([grouped.sum(axis=0), counts @ grouped])
            ma, mb, qa, qb = (aggregate[:, :4] / aggregate[:, 4:]).T
            for metric, array in [('delta_mae', mb - ma), ('delta_rmse', np.sqrt(qb) - np.sqrt(qa)),
                                  ('relative_mae_pct', 100 * (mb - ma) / mb)]:
                lo, hi = np.quantile(array[1:], [0.025, 0.975])
                estimates.append((env, new, base, metric, array[0], lo, hi, len(a), len(unique_blocks)))
    return pd.concat(individual), pd.DataFrame(estimates, columns=[
        'environment', 'model', 'reference', 'metric', 'estimate', 'lo', 'hi', 'n_groups', 'n_blocks'])


def run(out):
    sites, freq, counts, settings = observed()
    cfg = json.loads(CONFIG.read_text())
    out.mkdir(parents=True, exist_ok=True)
    cache = out / 'fold_audit'
    cache.mkdir(exist_ok=True)
    inputs = [Path(__file__), CONFIG, FIGURES.parent / 'scripts/ml_predict.py', GEA_CLASSIFICATION,
              FROZEN_GROUPS, ROOT / 'final_panel/samples.tsv', ROOT / 'final_panel_pilot/manifest.json',
              PILOT_RESULTS / 'prepared/checkpoint.json', PILOT_RESULTS / 'ml/predictions.tsv']
    receipt = {'sha256': {str(p.relative_to(ROOT)): sha(p) for p in inputs},
               'software': {name: version(name) for name in ('numpy', 'pandas', 'scipy', 'scikit-learn')},
               'group_index': sites.index.tolist(), 'alt_index': freq.columns.tolist(),
               'environments': settings['environments'], 'configuration': cfg, 'baseline_settings': settings['ml']}
    fingerprint = out / 'inputs.json'
    if fingerprint.exists() and json.loads(fingerprint.read_text()) != receipt:
        raise ValueError('Inputs changed. Use a new output directory.')
    fingerprint.write_text(json.dumps(receipt, indent=2) + '\n')
    majority = counts.idxmax(axis=1).where(counts.max(axis=1) / counts.sum(axis=1)
                                           > cfg['population_majority_fraction'], 'Mixed')
    blocks = sites.block.to_numpy()
    width = cfg['coarse_grid_degrees']
    coarse = (np.floor((sites.lon + 180) / width).astype(int).astype(str) + '_'
              + np.floor((sites.lat + 90) / width).astype(int).astype(str))
    schemes = {'canonical': (blocks, 0), 'buffer': (blocks, cfg['buffer_km']),
               'coarse_grid': (coarse.to_numpy(), 0),
               'longitude_region': (np.digitize(sites.lon, cfg['regional_longitude_boundaries']).astype(str), 0),
               'population': (majority.to_numpy(), 0)}
    lon = np.deg2rad(sites.lon)
    geo = np.column_stack((np.sin(lon), np.cos(lon), sites.lat))
    y = sites[settings['environments']].to_numpy()
    sv = freq.to_numpy()
    distances = pairwise_distance(sites)
    predictions, folds, stability = [], [], []
    total = sum(len(set(labels)) for labels, _ in schemes.values())
    for scheme, (strata, buffer) in schemes.items():
        for fold, (holdout, tr, te) in enumerate(splits(strata, blocks, distances, buffer), 1):
            checkpoint = cache / f'{scheme}_{fold:02d}.json.gz'
            if checkpoint.exists():
                with gzip.open(checkpoint, 'rt') as stream:
                    item = json.load(stream)
            else:
                try:
                    fitted, audit = fit_fold(geo, sv, y, tr, te, blocks, distances, buffer, settings['ml'], cfg)
                except ValueError as error:
                    if scheme == 'canonical' or not str(error).startswith(('Insufficient', 'Constant training', 'Training PCA rank', 'No estimable')):
                        raise
                    item = {'reason': str(error), 'rows': []}
                else:
                    rows = []
                    for model, (values, chosen) in fitted.items():
                        for ix, pos in enumerate(te):
                            for j, env in enumerate(settings['environments']):
                                k, alpha = chosen[j]
                                rows.append([scheme, sites.index[pos], holdout, env, model, y[pos, j],
                                             values[ix, j], alpha, k])
                    item = {'reason': '', 'rows': rows, 'audit': audit}
                item.update({'holdout': holdout, 'train': tr.tolist(), 'assessment': te.tolist()})
                stage = checkpoint.with_suffix('.tmp')
                stage.write_bytes(gzip.compress(json.dumps(item, separators=(',', ':')).encode(), mtime=0))
                stage.replace(checkpoint)
            folds.append((scheme, holdout, len(tr), len(te), len(set(blocks[tr])), item['reason']))
            predictions.extend(item['rows'])
            if scheme == 'canonical':
                for k in item['audit']['outer']['alt_indices']:
                    stability.append((holdout, freq.columns[k]))
            print(f'{datetime.now().astimezone().isoformat()} {len(folds)}/{total} {scheme} {holdout}', flush=True)
    oof = pd.DataFrame(predictions, columns=['scheme', *KEYS, 'truth', 'prediction', 'alpha', 'n_pcs'])
    main = oof[oof.scheme.eq('canonical')]
    if len(main) != len(sites) * len(settings['environments']) * len(MODELS) or main.duplicated(KEYS).any():
        raise ValueError('Canonical OOF has missing or repeated predictions.')
    legacy = read(PILOT_RESULTS / 'ml/predictions.tsv').set_index(KEYS).sort_index()
    replay = main[main.model.isin(LEGACY)].set_index(KEYS).sort_index()
    if not replay.index.equals(legacy.index):
        raise ValueError('Legacy replay differs in held-out keys.')
    np.testing.assert_allclose(replay[['truth', 'prediction', 'alpha']], legacy[['truth', 'prediction', 'alpha']],
                               rtol=1e-8, atol=1e-9)
    point, summary = paired(main, sites, cfg)
    profiles = pd.DataFrame(stability, columns=['holdout', 'locus'])
    stable = (profiles.groupby('locus').size().reindex(freq.columns, fill_value=0).rename('selected_folds')
              .rename_axis('locus').reset_index())
    stable['total_folds'] = len(set(blocks))
    for name, frame in {
        'predictions': oof, 'folds': pd.DataFrame(folds, columns=['scheme', 'holdout', 'n_train', 'n_test',
                                                                'n_train_blocks', 'reason']),
        'metrics': pd.concat([summarize(rows).assign(scheme=label) for label, rows in oof.groupby('scheme')]),
        'paired_group_errors': point, 'paired_metrics': summary, 'stability': stable,
        'groups': sites.drop(columns=[f'PC{i}' for i in range(1, 11)]).join(counts).assign(population=majority)
                  .rename_axis('group').reset_index(),
    }.items():
        write(frame, out / f'{name}.tsv')
    print(f'PASS: {len(main)} canonical OOF rows and {len(legacy)} verified legacy rows.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    run(parser.parse_args().out)
