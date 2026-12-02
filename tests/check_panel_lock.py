"""A substituted input and a modified file must both fail the frozen contract."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from panel_contract import digest,verify_lock

with TemporaryDirectory() as temp:
    root=Path(temp)
    for name in ('genotype','samples','groups'):(root/name).write_text(name+'\n')
    manifest=dict(status='FROZEN',panel_id='test',environment_variables=['bio3'],
                  files={name:dict(bytes=(root/name).stat().st_size,sha256=digest(root/name))
                         for name in ('genotype','samples','groups')},
                  model_inputs={name:name for name in ('genotype','samples','groups')})
    (root/'manifest.json').write_text(json.dumps(manifest))
    config=dict(panel_lock='manifest.json',panel_id='test',environments=['bio3'],
                **{name:root/name for name in ('genotype','samples','groups')})
    verify_lock(config,root/'run.json')
    swapped=dict(config,genotype=root/'other')
    try:verify_lock(swapped,root/'run.json')
    except ValueError:pass
    else:raise AssertionError('Substituted genotype was accepted')
    (root/'samples').write_text('edited\n')
    try:verify_lock(config,root/'run.json')
    except ValueError:pass
    else:raise AssertionError('Modified sample file was accepted')
print('PASS: correct contract accepted; substituted path and modified data rejected')
