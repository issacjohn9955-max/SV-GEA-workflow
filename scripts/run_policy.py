"""Prevent the historical engine from fitting unreviewed observed panels."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PILOTS = (ROOT / "pilot/run.json", ROOT / "final_panel_pilot/run.json")


def assert_legacy_allowed(path, prepare_only=False):
    if prepare_only:
        return
    config = json.loads(path.read_text())
    if config.get("kind") == "synthetic" or path.resolve() in PILOTS:
        return
    raise ValueError("Observed full-panel model fitting is blocked. Use deployment/preflight.py "
                     "for a dry run, or use the locked repository pilot for development.")
