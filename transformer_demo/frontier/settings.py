"""Shared CPU experiment configuration and output-directory selection."""
import json
import os
from pathlib import Path

MODULE=Path(__file__).resolve().parent
ROOT=Path(os.environ.get("CHICKENSV_FRONTIER_RUN",MODULE)).resolve()
SPEC=json.loads((MODULE/"configs/frontier.json").read_text())
if "CHICKENSV_FRONTIER_SEED" in os.environ:
    SPEC["seed"]=int(os.environ["CHICKENSV_FRONTIER_SEED"])
