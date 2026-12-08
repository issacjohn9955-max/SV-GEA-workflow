import hashlib
import json
import os
from datetime import datetime
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PRIVATE = ROOT / "private"
RESULTS = ROOT / "results"
REPORTS = ROOT / "reports"
LOGS = ROOT / "logs"
CHECKPOINTS = ROOT / "checkpoints"
MANIFESTS = ROOT / "data_manifests"
CFG = json.loads((ROOT / "configs/demo.json").read_text())
NA, MASK, PAD = 3, 4, 5
MECHANISMS = ("random05", "random15", "random30", "block15", "structured15")


def digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, value):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def load_panel():
    return np.load(PRIVATE / "panel.npz", allow_pickle=False)


def log(message):
    print(f"[{datetime.now().astimezone().isoformat(timespec='seconds')}] {message}", flush=True)


def env_path(name, default):
    return Path(os.getenv(name, default))
