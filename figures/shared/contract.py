"""Shared appearance and file locations for the frozen-panel figures."""
import json
from pathlib import Path

FIGURES = Path(__file__).resolve().parents[1]
ROOT = FIGURES.parent
ASSETS = FIGURES / "shared/assets"
BREED_CLASSIFICATION = FIGURES / "fig1/data/breed_classification.tsv"
GEA_CLASSIFICATION = FIGURES / "fig1/output/gea/data/individual_classification.tsv"
FROZEN_GROUPS = ROOT / "final_panel/groups.tsv"
PILOT_RESULTS = ROOT / "final_panel_pilot/results"

APPEARANCE = json.loads((ASSETS.parent / "appearance.json").read_text())
CLIMATE = APPEARANCE["environment"]
POPULATION = APPEARANCE["population"]
ENV = list(CLIMATE)
UNIT = dict(zip(ENV, ["index", "CV (%)", "mm", "m/s", "W/m²"]))
