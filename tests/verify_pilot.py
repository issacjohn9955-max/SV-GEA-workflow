"""Verify the released fixture and compare a reconstructed pilot with reference outputs."""
import argparse
from hashlib import sha256
import json
import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal
from pathlib import Path


def verify(pilot, output):
    for line in (pilot/'SHA256SUMS').read_text().splitlines():
        expected_hash, path = line.split('  ',1)
        target = pilot/path
        if sha256(target.read_bytes()).hexdigest() != expected_hash:
            raise ValueError(f'Checksum mismatch: {path}')
    progress=json.loads((output/'progress.json').read_text())
    if progress['status']!='complete' or len(progress['completed'])!=12:
        raise ValueError('Complete all twelve workflow stages before comparison.')
    comparison=pilot/'expected'
    for path in sorted(comparison.rglob('*.tsv')):
        observed=output/path.relative_to(comparison)
        a=pd.read_csv(observed,sep='\t')
        e=pd.read_csv(path,sep='\t')
        try:
            assert_frame_equal(a,e,check_dtype=False,rtol=1e-6,atol=1e-8)
        except AssertionError as error:
            raise AssertionError(f'{observed.name} in {observed.parent.name}: {error}') from error
    for item in ['prepared/settings.json','ml/scope.json']:
        if json.loads((output/item).read_text()) != json.loads((comparison/item).read_text()):
            raise ValueError(f'Scope mismatch: {item}')
    design=pd.read_csv(output/'prepared/group_design.tsv',sep='\t').set_index('id')
    fold=pd.read_csv(output/'ml/folds.tsv',sep='\t')
    if not fold.group.is_unique or (fold.holdout!=fold.group.map(design.block)).any():
        raise ValueError('Group and block assignment disagrees with ML holds.')
    reference=None
    for pc in (3,5,10):
        rows=pd.read_csv(output/f'rda_pc{pc}/permutations.tsv.gz',sep='\t').to_numpy()-1
        if not np.array_equal(design.block.to_numpy()[rows],np.broadcast_to(design.block.to_numpy(),rows.shape)):
            raise ValueError(f'RDA permutation crosses a fixed block for PC{pc}.')
        if reference is not None and not np.array_equal(reference,rows):
            raise ValueError('RDA PC settings did not use identical permutations.')
        reference=rows
    print('PASS: input hashes, 12 stages, model summaries, ML predictions and blocked RDA permutations.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--pilot',type=Path,default=Path(__file__).resolve().parents[1]/'pilot')
    args=p.parse_args()
    verify(args.pilot,args.output)
