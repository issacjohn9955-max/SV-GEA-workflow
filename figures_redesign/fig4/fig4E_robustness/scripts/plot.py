#!/usr/bin/env python3
from pathlib import Path
import sys

PANEL = Path(__file__).resolve().parents[1]
SHARED = PANEL.parent / "shared"
sys.path[:0] = [str(SHARED / "utils"), str(SHARED / "theme")]

from common import entry
from panel import render

if __name__ == "__main__":
    entry(PANEL, render)
