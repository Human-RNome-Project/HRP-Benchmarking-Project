#!/usr/bin/env python3
"""Run the RNOme NeoNASE tRNA search and export the projected evidence.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "trna_ambiguity"))
from container_pipeline import main

if __name__ == "__main__":
    main(enhanced=True)
