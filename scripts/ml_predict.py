"""Origin-climate prediction by nested, grouped cross-validation."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import solve
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut

MODELS = ('mean', 'geography', 'sv', 'geography_sv')


def standardize(x, train, test, fraction, cap):
    a = x[train]
    count = np.isfinite(a).sum(axis=0)
    mean = np.divide(np.nansum(a, axis=0), count, out=np.zeros(a.shape[1]), where=count > 0)
    centered = a - mean
    variance = np.divide(np.nansum(centered**2, axis=0), count, out=np.zeros(a.shape[1]), where=count > 0)
    valid = np.flatnonzero((count >= np.ceil(fraction * len(train))) & (variance > 1e-12))
    keep = valid[np.argsort(-variance[valid], kind='stable')[:cap]]
    if not len(keep):
        raise ValueError('No estimable training features. Review the block design or marker callability.')
    scale = np.sqrt(variance[keep])
    z_train = np.nan_to_num(centered[:, keep] / scale, nan=0.0)
    z_test = np.nan_to_num((x[test][:, keep] - mean[keep]) / scale, nan=0.0)
    return z_train, z_test, keep


def linear_kernel(train, test):
    return train @ train.T / train.shape[1], test @ train.T / train.shape[1]


def kernel(x, train, test, fraction, cap):
    z_train, z_test, keep = standardize(x, train, test, fraction, cap)
    return linear_kernel(z_train, z_test), len(keep)


def kernels(geo, sv, train, test, config):
    g, _ = kernel(geo, train, test, 1, geo.shape[1])
    s, count = kernel(sv, train, test, config['min_train_group_fraction'], config['marker_cap'])
    joint = tuple((a+b)*.5 for a,b in zip(g,s))
    return (g,s,joint), count


def ridge(matrix, y, alpha):
    train, test = matrix
    center = y.mean(axis=0)
    weights = solve(train + np.eye(len(train))*alpha, y-center, assume_a='pos', check_finite=False)
    return test @ weights + center


def fit(prepared, out):
    cfg = json.loads((prepared/'settings.json').read_text())
    opt = cfg['ml']
    variables = cfg['environments']
    data = pd.read_csv(prepared/'group_design.tsv', sep='\t', index_col='id', dtype={'id':str,'block':str})
    frequency = pd.read_csv(prepared/'group_frequency_all.tsv.gz', sep='\t', index_col='id', dtype={'id':str})
    if not data.index.equals(frequency.index) or not data.index.is_unique or not frequency.columns.is_unique:
        raise ValueError('Group design and frequency IDs/order disagree.')
    groups = data['block'].to_numpy() if opt['outer_unit']=='block' else data.index.to_numpy()
    if pd.isna(groups).any() or len(set(groups)) < 4:
        raise ValueError('Provide at least four nonempty holdout units.')
    y = data[variables].to_numpy(float)
    if not np.isfinite(y).all() or (y.var(axis=0)==0).any():
        raise ValueError('Climate targets must be finite and variable.')
    lon = np.deg2rad(data.lon.to_numpy(float))
    geo = np.column_stack((np.sin(lon), np.cos(lon), data.lat))
    sv = frequency.to_numpy(float)
    alpha = np.asarray(opt['alphas'], float)
    results, splits = [], []
    for train, test in LeaveOneGroupOut().split(y, groups=groups):
        holdout = groups[test[0]]
        inner = min(opt['inner_folds'], len(set(groups[train])))
        errors = np.zeros((len(MODELS)-1,len(alpha),len(variables)))
        for inner_train, inner_test in GroupKFold(n_splits=inner).split(train, groups=groups[train]):
            tr, te = train[inner_train], train[inner_test]
            matrices, _ = kernels(geo, sv, tr, te, opt)
            for i, matrix in enumerate(matrices):
                for j, penalty in enumerate(alpha):
                    errors[i,j] += np.abs(y[te]-ridge(matrix, y[tr], penalty)).sum(axis=0)
        best = alpha[errors.argmin(axis=1)]
        matrices, count = kernels(geo, sv, train, test, opt)
        predictions = [np.broadcast_to(y[train].mean(axis=0), (len(test),len(variables)))]
        for i, matrix in enumerate(matrices):
            predictions.append(np.column_stack([ridge(matrix,y[train,j],best[i,j]) for j in range(len(variables))]))
        for pos, ix in enumerate(test):
            site = data.index[ix]
            splits.append((site, holdout, len(train), len(test), count))
            for j,var in enumerate(variables):
                for i,model in enumerate(MODELS):
                    results.append((site,holdout,var,model,y[ix,j],predictions[i][pos,j],best[i-1,j] if i else np.nan))
    oof = pd.DataFrame(results, columns=['group','holdout','environment','model','truth','prediction','alpha'])
    if oof.duplicated(['group','environment','model']).any() or len(oof) != len(data)*len(variables)*len(MODELS):
        raise ValueError('Invalid held-out prediction coverage.')
    loss = oof.assign(error=oof.truth-oof.prediction)
    performance=[]
    for env, rows in loss.groupby('environment',sort=False):
        baseline = rows[rows.model.eq('mean')]
        sst = np.square(baseline.truth-baseline.truth.mean()).sum()
        baseline_sse = np.square(baseline.error).sum()
        for model, values in rows.groupby('model',sort=False):
            sse = np.square(values.error).sum()
            performance.append((env,model,len(values),values.error.abs().mean(),
                                np.sqrt(sse/len(values)),1-sse/sst,1-sse/baseline_sse))
    out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(performance,columns=['environment','model','n_groups','mae','rmse','pooled_r2',
                                      'skill_vs_mean']).to_csv(out/'metrics.tsv',sep='\t',index=False)
    oof.to_csv(out/'predictions.tsv',sep='\t',index=False)
    pd.DataFrame(splits,columns=['group','holdout','n_train_groups','n_test_groups','n_sv_features']).to_csv(
        out/'folds.tsv',sep='\t',index=False)
    (out/'scope.json').write_text(json.dumps({'groups':len(data),'outer_unit':opt['outer_unit'],
                                              'n_holdouts':len(set(groups)),'settings':opt},indent=2)+'\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('prepared',type=Path)
    p.add_argument('out',type=Path)
    args = p.parse_args()
    fit(args.prepared,args.out)
