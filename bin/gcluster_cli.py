#!/usr/bin/env python3
"""Stable executable entry point; implementation in gcluster.cli.main."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gcluster.cli.main import main
if __name__ == "__main__":
    raise SystemExit(main())
