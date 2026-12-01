"""Check estimability and report collinearity for the joint climate models."""
import numpy as np
import pandas as pd


def diagnose(frame, terms, unit, pc_count, latent_k=0):
    values = frame[terms].to_numpy(float, copy=True)
    constants = [term for term, spread in zip(terms, np.ptp(values, axis=0)) if spread == 0]
    label = f'{unit} PC{pc_count}'
    if constants:
        raise ValueError(f'{label} has constant predictors: {", ".join(constants)}.')
    values -= values.mean(axis=0)
    norm = np.linalg.norm(values, axis=0)
    _, singular, axes = np.linalg.svd(values / norm, full_matrices=False)
    tolerance = max(values.shape) * np.finfo(float).eps * singular[0]
    rank = int((singular > tolerance).sum())
    if rank != len(terms):
        raise ValueError(f'{label} predictors are linearly dependent (rank {rank}/{len(terms)}): '
                         f'{", ".join(terms)}.')
    vif = ((axes / singular[:, None]) ** 2).sum(axis=0)
    common = {'unit': unit, 'pc_count': pc_count}
    summary = {**common, 'rows': len(values), 'predictor_count': len(terms), 'predictor_rank': rank,
               'residual_df': len(values) - 1 - rank - latent_k, 'max_vif': float(vif.max()),
               'singular_value_ratio': float(singular[0] / singular[-1])}
    rows = [{**common, 'term': term, 'vif': score, 'vif_gt_5': score > 5}
            for term, score in zip(terms, vif)]
    return summary, rows


def write_diagnostics(groups, individuals, config, pc_counts, out):
    variables = config['environments']
    baseline = variables + (['lon', 'lat'] if config['adjust_geography'] else [])
    summaries, vifs = [], []
    for count in pc_counts:
        terms = baseline + [f'PC{i}' for i in range(1, count + 1)]
        for unit, frame, k in (('group', groups, 0), ('individual', individuals, config['lfmm_k'])):
            summary, rows = diagnose(frame, terms, unit, count, k)
            summaries.append(summary)
            vifs.extend(rows)
    pd.DataFrame(summaries).to_csv(out/'environment_design.tsv', sep='\t', index=False)
    pd.DataFrame(vifs).to_csv(out/'environment_vif.tsv', sep='\t', index=False)
    groups[variables].corr().to_csv(out/'environment_correlations.tsv', sep='\t', index_label='environment')
