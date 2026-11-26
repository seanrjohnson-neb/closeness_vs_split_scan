#!/usr/bin/env python3
"""Print one config value for the Makefile: ``cfg.py FAM KEY`` or ``cfg.py KEY``."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import load_config  # noqa: E402

cfg = load_config()
print(cfg["networks"][sys.argv[1]][sys.argv[2]] if len(sys.argv) == 3 else cfg[sys.argv[1]])
