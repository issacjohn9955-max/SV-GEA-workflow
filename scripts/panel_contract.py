"""Verify an immutable panel manifest before accepting model input paths."""
from hashlib import sha256
import json
from pathlib import Path
from restore_panel_data import restore


def digest(path):
    h = sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def verify_lock(config, config_path):
    if 'panel_lock' not in config:
        return None
    lock = Path(config_path).parent / config['panel_lock']
    panel = json.loads(lock.read_text())
    if panel['status'] != 'FROZEN' or panel['panel_id'] != config.get('panel_id'):
        raise ValueError('Panel ID/status differs from the frozen contract.')
    root = lock.parent.resolve()
    for name, record in panel['files'].items():
        target = (root/name).resolve()
        if not target.is_relative_to(root):
            raise ValueError('Panel manifest path escapes its directory.')
        if not target.exists() and (root/'storage.json').exists():
            restore(root,name,record)
        if target.stat().st_size != record['bytes'] or digest(target) != record['sha256']:
            raise ValueError(f'Frozen panel file changed: {name}. Create a new panel version.')
    for key, name in panel['model_inputs'].items():
        if Path(config[key]).resolve() != (root/name).resolve():
            raise ValueError(f'{key} does not use the frozen panel input.')
    if config['environments'] != panel['environment_variables']:
        raise ValueError('Environmental variable order differs from the frozen panel.')
    return panel
