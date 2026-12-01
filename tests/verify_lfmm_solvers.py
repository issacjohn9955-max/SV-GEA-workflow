"""Compare the LEA and Gram LFMM2 solvers on the same prepared input."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal


def verify(lea, gram):
    lea_settings = json.loads((lea/'prepared/settings.json').read_text())
    gram_settings = json.loads((gram/'prepared/settings.json').read_text())
    if lea_settings.pop('lfmm_solver', 'lea') != 'lea' or gram_settings.pop('lfmm_solver', None) != 'gram':
        raise ValueError('Expected one LEA run and one Gram run.')
    if lea_settings != gram_settings:
        raise ValueError('Model settings differ beyond the solver.')
    for pc in (3, 5, 10):
        maxima = {}
        for filename in ('associations.tsv.gz', 'diagnostics.tsv', 'discoveries.tsv'):
            model = f'lfmm_pc{pc}'
            a = pd.read_csv(lea/model/filename, sep='\t')
            b = pd.read_csv(gram/model/filename, sep='\t')
            assert_frame_equal(a, b, check_dtype=False, rtol=1e-7, atol=1e-9)
            if filename == 'associations.tsv.gz':
                for field in ('beta', 'statistic', 'p_gc', 'q'):
                    difference = (a[field] - b[field]).abs().dropna()
                    maxima[field] = float(difference.max()) if len(difference) else None
                if not np.isfinite(a['statistic']).any():
                    raise ValueError(f'PC{pc} has no tested loci.')
        print(f'PASS PC{pc}: maximum absolute differences {maxima}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('lea', type=Path)
    parser.add_argument('gram', type=Path)
    args = parser.parse_args()
    verify(args.lea, args.gram)
