#!/usr/bin/env python3
"""Run the fixed 32-table, equal-weight low-FP lattice classifier."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from llsh.runtime import cli

if __name__ == "__main__":
    cli(Path(__file__).with_name("profile.json"))
