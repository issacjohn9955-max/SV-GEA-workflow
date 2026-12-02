"""Reassemble split Git storage and verify the unchanged frozen logical input."""
from pathlib import Path
import argparse
import hashlib
import json
import os


def restore(root, name, frozen):
    root=Path(root).resolve()
    storage=json.loads((root/'storage.json').read_text())
    if storage['file']!=name or storage['sha256']!=frozen['sha256'] or storage['bytes']!=frozen['bytes']:
        raise ValueError('Split storage does not describe the frozen genotype file.')
    target=(root/name).resolve()
    if not target.is_relative_to(root):
        raise ValueError('Genotype storage path escapes its directory.')
    temporary=target.with_name(target.name+'.restoring')
    total=0
    complete=hashlib.sha256()
    try:
        with temporary.open('wb') as output:
            for part in storage['parts']:
                source=(root/part['file']).resolve()
                if not source.is_relative_to(root):
                    raise ValueError('Part path escapes the panel directory.')
                h=hashlib.sha256();size=0
                with source.open('rb') as stream:
                    for data in iter(lambda:stream.read(2**20),b''):
                        output.write(data);h.update(data);complete.update(data);size+=len(data)
                if size!=part['bytes'] or h.hexdigest()!=part['sha256']:
                    raise ValueError('Genotype storage part changed: '+part['file'])
                total+=size
        if total!=frozen['bytes'] or complete.hexdigest()!=frozen['sha256']:
            raise ValueError('Reassembled genotype differs from the frozen manifest.')
        os.replace(temporary,target)
    finally:
        temporary.unlink(missing_ok=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('panel',type=Path)
    args=parser.parse_args()
    manifest=json.loads((args.panel/'manifest.json').read_text())
    storage=json.loads((args.panel/'storage.json').read_text())
    name=storage['file'];restore(args.panel,name,manifest['files'][name])
    print('Restored and verified:',args.panel/name)
