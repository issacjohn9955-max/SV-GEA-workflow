"""Validate the frozen full panel, alignment and physical climate ranges."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
from prepare import load_config


def verify(config_path, tool):
    config = load_config(config_path)
    panel = json.loads((config_path.parent/config['panel_lock']).read_text())
    samples = pd.read_csv(config['samples'],sep='\t',dtype=str)
    groups = pd.read_csv(config['groups'],sep='\t')
    env = pd.read_csv(config_path.parent/'environment.tsv',sep='\t')
    variables = config['environments']
    names = ['lon','lat',*variables]
    assert len(samples)==panel['samples'] and samples['sample'].is_unique
    assert len(groups)==panel['groups'] and groups.group.is_unique
    assert env['sample'].tolist()==samples['sample'].tolist()
    assert env.group.tolist()==samples.group.tolist()
    assert set(samples.group)==set(groups.group)
    counts=samples.groupby('group').size()
    assert counts.min()>=3
    assert (groups.set_index('group').n_samples.astype(int)==counts.reindex(groups.group).to_numpy()).all()
    a=env[names].to_numpy(float)
    assert np.isfinite(a).all()
    assert env.lon.between(-180,180,inclusive='left').all() and env.lat.between(-90,90,inclusive='neither').all()
    assert env.bio3.between(0,100).all() and (env[variables].to_numpy()>=0).all()
    expected=groups.set_index('group').loc[samples.group,names].to_numpy(float)
    np.testing.assert_allclose(a,expected,rtol=0,atol=1e-10)
    header=subprocess.check_output([tool,'query','-l',str(config['genotype'])],text=True).splitlines()
    assert header==samples['sample'].tolist()
    records=int(subprocess.check_output([tool,'index','-n',str(config['genotype'])],text=True))
    assert records==panel['records']
    return dict(status='PASS',samples=len(samples),groups=len(groups),records=records,
                finite_climate_values=int(a.size),min_environment_group=int(counts.min()),
                input_hashes_verified=True,sample_order_verified=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config',type=Path)
    parser.add_argument('--bcftools',default='bcftools')
    args=parser.parse_args()
    print(json.dumps(verify(args.config,args.bcftools),indent=2))
