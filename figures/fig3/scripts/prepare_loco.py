"""Verify frozen BCF, replay genome PCA and compute independent Chr1-excluded PC scores."""
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from figures.shared.contract import FIGURES, GEA_CLASSIFICATION, ROOT
sys.path.insert(0, str(ROOT / 'scripts'))
from prepare import pca, query_bcf
from restore_panel_data import restore
from formal_circos import marker_identity


def progress(n, label):
    print(f'{datetime.now().astimezone().isoformat()} {n}/4 {label}', flush=True)


def prepare(out, bcftools):
    panel = ROOT / 'final_panel'
    manifest = json.loads((panel / 'manifest.json').read_text())
    name = manifest['model_inputs']['genotype']
    ids = pd.read_csv(panel / 'samples.tsv', sep='\t').set_index('sample')
    cls = pd.read_csv(GEA_CLASSIFICATION, sep='\t').set_index('sample').loc[ids.index]
    if not cls.group.equals(ids.group):
        raise ValueError('Classified roster differs from frozen sample groups.')
    g = cls.population_category.eq('Chinese indigenous').to_numpy()
    out.mkdir(exist_ok=True, parents=True)
    columns = [f'PC{i}' for i in range(1, 11)]
    with TemporaryDirectory(prefix='frozen-panel-', dir=out) as staging:
        tmp = Path(staging)
        storage = [panel / 'storage.json', panel / 'genotype_parts']
        for path in storage:
            # restore enforces path containment. Copy the small split payload into staging.
            if path.is_dir():
                import shutil
                shutil.copytree(path, tmp / path.name)
            else:
                (tmp / path.name).write_bytes(path.read_bytes())
        bcf = tmp / name
        restore(tmp, name, manifest['files'][name])
        if subprocess.check_output([bcftools, 'query', '-l', bcf], text=True).splitlines() != ids.index.tolist():
            raise ValueError('Frozen BCF order differs from sample manifest.')
        progress(1, 'frozen_BCF_verified')
        dose, ploidy, markers = query_bcf(bcf, ids.index.tolist(), bcftools)
        del ploidy
        if len(markers) != 79_173 or not markers.locus.is_unique:
            raise ValueError('Unexpected frozen ALT catalog.')
        header = subprocess.check_output([bcftools, 'view', '-h', bcf], text=True)
        (tmp / 'header.txt').write_text(header)
        contigs = []
        for line in header.splitlines():
            if line.startswith('##contig=<'):
                attrs = dict(item.split('=', 1) for item in line[10:-1].split(',') if '=' in item)
                if 'length' in attrs:
                    contigs.append((attrs['ID'], int(attrs['length'])))
        pd.DataFrame(contigs, columns=['chrom', 'length']).to_csv(out / 'grcg7b_contigs.tsv', sep='\t', index=False)
        (out / 'grcg7b_alt_identity.json').write_text(json.dumps({
            'bcf_sha256': manifest['files'][name]['sha256'], 'alt_columns': len(markers),
            'alt_identity_sha256': marker_identity(markers),
        }, indent=2) + '\n')
        progress(2, 'ALT_dosage_decoded')
        scores, eigen, keep = pca(dose)
        ref = pd.read_csv(FIGURES / 'fig1/data/genome_pca/final1505_genome_PC1_PC10.tsv', sep='\t')
        e = pd.read_csv(ROOT / 'docs/parameter_review_20261202/final1505_genome_pca_all_eigenvalues.tsv', sep='\t')
        np.testing.assert_allclose(scores, ref[columns], atol=1e-9, rtol=1e-7)
        np.testing.assert_allclose(eigen, e.eigenvalue, atol=1e-9, rtol=1e-7)
        progress(3, 'whole_genome_PCA_reproduced')
        coords = markers.chrom.astype(str).str.removeprefix('chr')
        outside = coords.ne('1').to_numpy()
        totals = {}
        for label, roster in (('full', np.ones(len(g), dtype=bool)), ('chinese_indigenous', g)):
            pcs, vals, retained = pca(dose[np.ix_(roster, outside)])
            pd.DataFrame(pcs, columns=columns, index=ids.index[roster]).to_csv(
                out / f'loco_{label}_scores.tsv', sep='\t', index_label='sample')
            pd.DataFrame({'pc': np.arange(1, len(vals)+1), 'eigenvalue': vals, 'pve': vals/vals.sum()}).to_csv(
                out / f'loco_{label}_eigen.tsv', sep='\t', index=False)
            totals[label] = {'samples': int(roster.sum()), 'variable_columns': int(retained.sum())}
        del dose
    files = [p for p in out.glob('*.tsv')]
    (out / 'loco_receipt.json').write_text(json.dumps({'status': 'PASS', 'frozen_bcf': manifest['files'][name],
        'archive_pca_reproduced': True, 'whole_genome_variable_columns': int(keep.sum()),
        'genome_alt_columns': len(markers), 'outside_chr1_alt_columns': int(outside.sum()), 'cohorts': totals,
        'bcftools': subprocess.check_output([bcftools, '--version'], text=True).splitlines()[0],
        'numpy': np.__version__, 'sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}
    }, indent=2) + '\n')
    progress(4, 'LOCO_outputs_verified')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--bcftools', default='bcftools')
    args = parser.parse_args()
    prepare(args.out, args.bcftools)
