#!/usr/bin/env python3
"""Run LFP: the lattice classifier tuned for fewer than 50 false positives."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from llsh.runtime import cli

if __name__ == "__main__":
    cli(Path(__file__).with_name("profile.json"))
