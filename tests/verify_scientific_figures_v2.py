"""Verify audit folds, leakage invariants, metric definitions and the formal figure contract."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'figures/fig5/scripts'), str(ROOT / 'figures/fig3/scripts')]
from analyze import CONFIG, KEYS, LEGACY, MODELS, PAIRS, observed, pairwise_distance, prepare_fold, read, sha
from formal_circos import ENV, build, formal, marker_identity, validate
from figures.shared.contract import FIGURES, PILOT_RESULTS

DEFAULT = FIGURES / 'fig5/data'


def test_leakage(sites, freq, settings, audit, ranks):
    lon = np.deg2rad(sites.lon)
    geo = np.column_stack((np.sin(lon), np.cos(lon), sites.lat))
    sv = freq.to_numpy().copy()
    tr, te = np.array(audit['train']), np.array(audit['assessment'])
    _, original = prepare_fold(geo, sv, tr, te, settings, ranks)
    sv[te[0], :] = np.linspace(0, 1, sv.shape[1])
    geo[te[0], :] = [100, -100, 100]
    _, changed = prepare_fold(geo, sv, tr, te, settings, ranks)
    assert original['alt_indices'] == changed['alt_indices'] == audit['alt_indices']
    for key in ('train_pca_scores_kernel', 'pca_eigenvalues_kernel'):
        np.testing.assert_allclose(original[key], audit[key], atol=1e-9)
        np.testing.assert_allclose(original[key], changed[key], atol=1e-13)
    assert np.max(np.abs(np.asarray(changed['assessment_pca_scores_kernel']) -
                         np.asarray(audit['assessment_pca_scores_kernel']))) > 1e-4


def check_ml(data):
    sites, freq, _, settings = observed()
    inputs = json.loads((data / 'inputs.json').read_text())
    assert all(sha(ROOT / p) == value for p, value in inputs['sha256'].items())
    assert inputs['group_index'] == sites.index.tolist() and inputs['alt_index'] == freq.columns.tolist()
    blocks = sites.block.to_numpy()
    cfg = json.loads(CONFIG.read_text())
    dist = pairwise_distance(sites)
    actual_folds = read(data / 'folds.tsv')
    archives = sorted((data / 'fold_audit').glob('*.json.gz'))
    assert len(archives) == len(actual_folds) == 98
    keys_seen = set()
    for file in archives:
        scheme = file.stem.removesuffix('.json').rsplit('_', 1)[0]
        with gzip.open(file, 'rt') as reader:
            fold = json.load(reader)
        keys_seen.add((scheme, fold['holdout']))
        tr, te = np.asarray(fold['train'], dtype=int), np.asarray(fold['assessment'], dtype=int)
        assert not np.intersect1d(tr, te).size and not np.intersect1d(blocks[tr], blocks[te]).size
        if scheme == 'canonical':
            assert set(tr) | set(te) == set(range(84)) and len(set(blocks[te])) == 1
            assert fold['holdout'] == blocks[te][0]
        if fold['reason']:
            assert scheme != 'canonical' and not fold['rows']
            continue
        if scheme == 'buffer':
            assert dist[np.ix_(tr, te)].min() > cfg['buffer_km']
        outer, inner = fold['audit']['outer'], fold['audit']['inner']
        assert outer['train'] == fold['train'] and outer['assessment'] == fold['assessment']
        assessed = set()
        errors = {}
        climate = sites[ENV].to_numpy()
        for item in inner:
            a, b = set(item['train']), set(item['assessment'])
            assert a <= set(tr) and b <= set(tr) and not a & b and not b & assessed
            assert not np.intersect1d(blocks[list(a)], blocks[list(b)]).size
            if scheme == 'buffer':
                assert dist[np.ix_(list(a), list(b))].min() > cfg['buffer_km']
            assessed.update(b)
            for choice in item['validation_predictions']:
                key = (choice['model'], choice['n_pcs'], choice['alpha'])
                residual = climate[item['assessment']] - np.asarray(choice['prediction'])
                errors[key] = errors.get(key, np.zeros(len(ENV))) + np.abs(residual).sum(axis=0)
        assert assessed == set(tr)
        selected = {}
        for model in MODELS[1:]:
            choices = [k for k in errors if k[0] == model]
            selected[model] = [choices[i][1:] for i in np.argmin([errors[k] for k in choices], axis=0)]
        for _, group, held, env, model, truth, _, alpha, k in fold['rows']:
            ix = sites.index.get_loc(group)
            assert ix in te and held == fold['holdout'] and truth == sites.loc[group, env]
            if model != 'mean':
                assert (k, alpha) == selected[model][ENV.index(env)]
        if file.name == 'canonical_01.json.gz':
            for sub in (outer, inner[0]):
                test_leakage(sites, freq, settings['ml'], sub, cfg['pca_components'])
    assert keys_seen == set(zip(actual_folds.scheme, actual_folds.holdout))
    oof = read(data / 'predictions.tsv')
    metrics = read(data / 'metrics.tsv')
    expected_scope = oof.groupby('scheme').group.nunique()
    assert expected_scope['canonical'] == 84
    assert not oof.duplicated(['scheme', *KEYS]).any()
    assert len(oof) == expected_scope.sum() * len(MODELS) * len(ENV)
    for row in metrics.itertuples():
        sel = oof.query('scheme == @row.scheme and environment == @row.environment')
        group = sel[sel.model.eq(row.model)].set_index('group').sort_index()
        baseline = sel[sel.model.eq('mean')].set_index('group').sort_index()
        assert group.index.equals(baseline.index) and row.n_groups == len(group)
        y, pred = group.truth.to_numpy(), group.prediction.to_numpy()
        eps = y-pred
        sse = eps @ eps
        observed_centered = y-y.mean()
        base_error = (baseline.truth - baseline.prediction).to_numpy()
        result = [np.mean(abs(eps)), np.sqrt(sse/len(eps)), 1-sse/(observed_centered @ observed_centered),
                  1-sse/(base_error @ base_error)]
        np.testing.assert_allclose(result, [row.mae, row.rmse, row.pooled_r2, row.skill_vs_mean], atol=1e-11)
    archive = read(PILOT_RESULTS / 'ml/predictions.tsv').set_index(KEYS).sort_index()
    replay = oof[oof.scheme.eq('canonical') & oof.model.isin(LEGACY)].set_index(KEYS).sort_index()
    assert replay.index.equals(archive.index)
    np.testing.assert_allclose(replay[['truth','prediction','alpha']], archive[['truth','prediction','alpha']],
                               atol=1e-9, rtol=1e-8)
    points = read(data / 'paired_group_errors.tsv')
    paired = read(data / 'paired_metrics.tsv')
    assert len(points) == 84*5*len(PAIRS)
    for key, group in points.groupby(['environment', 'model', 'reference']):
        env, model, ref = key
        assert group.block.nunique() == 34 and len(group) == 84
        r = paired.query('environment == @env and model == @model and reference == @ref').set_index('metric')
        a, b = group.ae_model.to_numpy(), group.ae_reference.to_numpy()
        np.testing.assert_allclose(group.delta_ae, b-a, atol=1e-10)
        estimates = [np.mean(b-a), np.sqrt(b@b/len(b))-np.sqrt(a@a/len(a)), 100*(1-a.mean()/b.mean())]
        np.testing.assert_allclose(estimates, r.loc[['delta_mae','delta_rmse','relative_mae_pct'], 'estimate'], atol=1e-10)
        assert r.lo.le(r.hi).all()
    print(f'PASS: {len(archives)} nested holdout audits, held-out perturbation, {len(replay)} baseline predictions, '
          f'{len(metrics)} metric rows and {len(paired)} paired contrasts.')


def check_formal():
    markers = pd.DataFrame({'locus': ['SV000000001_A1', 'SV000000002_A2'], 'chrom': ['1', '2'],
        'position': [1, 555], 'end': [10, 555], 'record_id': ['fixtureA', 'fixtureB'], 'alt_index': [1, 2],
        'sv_type': ['deletion', 'insertion']})
    contigs = pd.DataFrame({'chrom': ['1', '2'], 'length': [2_050_000, 600_000]})
    valid = pd.DataFrame([(locus, env, .001, .005, 'tested', env == 'bio3') for locus in markers.locus for env in ENV],
                         columns=['locus','environment','p','q','status','robust_candidate'])
    valid.loc[0, ['p', 'q', 'status', 'robust_candidate']] = [np.nan, np.nan, 'untested', False]
    assert marker_identity(markers) == marker_identity(markers.iloc[::-1])
    assert marker_identity(markers) != marker_identity(markers.assign(position=[2, 555]))
    joined = validate(markers, valid, contigs, .05)
    assert len(joined) == len(markers)*len(ENV)
    for bad_markers, bad_associations in [(markers.assign(end=9_000_000), valid),
                                          (markers, valid.iloc[:-1]),
                                          (markers, valid.assign(robust_candidate=True))]:
        try:
            validate(bad_markers, bad_associations, contigs, .05)
        except ValueError:
            pass
        else:
            raise AssertionError('Invalid formal fixture accepted')
    with TemporaryDirectory(prefix='circos-test-') as tmp:
        root = Path(tmp)
        fig = build(markers, joined, contigs, .05, 'Synthetic regression fixture')
        fig.savefig(root / 'temporary_regression_fixture.pdf')
        assert (root / 'temporary_regression_fixture.pdf').read_bytes().startswith(b'%PDF')
        (root / 'manifest.json').write_text(json.dumps({'panel_id': 'chicken_sv_gea_1505_chr1_10mb_20261202',
            'scope': 'pilot', 'kind': 'observed', 'assembly': 'GRCg7b'}))
        try:
            formal(root, root / 'rejected')
        except ValueError:
            pass
        else:
            raise AssertionError('Pilot label was accepted as formal data')
        assert not (root / 'rejected').exists()
    print('PASS: formal Circos valid mapping and rendering fixture; invalid coordinates, missing keys and pilot scope rejected.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=DEFAULT)
    args = parser.parse_args()
    check_ml(args.data)
    check_formal()
    if args.data.resolve() == DEFAULT:
        subprocess.run(['sha256sum', '--quiet', '-c', FIGURES / 'fig5/validation/analysis_SHA256SUMS'],
                       cwd=args.data, check=True)
