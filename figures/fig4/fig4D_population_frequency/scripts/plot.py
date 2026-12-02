#!/usr/bin/env python3
from pathlib import Path
import sys

PANEL = Path(__file__).resolve().parents[1]
SCRIPTS = PANEL.parent / "scripts"
sys.path[:0] = [str(SCRIPTS / "utils"), str(SCRIPTS)]

from common import entry
from panel import render

if __name__ == "__main__":
    entry(PANEL, render)
