"""Test setup: the folders of the tools on the path, and a stand-in for
slsdet where the detector software is not installed."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for sub in ("", "patterntools", "analysis", "detector", "plotting", "trimming", "scripts", "tests"):
    path = str(ROOT / sub)
    if path not in sys.path:
        sys.path.insert(0, path)

import matplotlib  # noqa: E402

matplotlib.use("Agg")

import fake_slsdet  # noqa: E402

fake_slsdet.install()
