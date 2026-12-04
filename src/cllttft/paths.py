"""Repository locations. Patient-level input data are not stored in the repository; set CLL_DATA to the folder
holding them (default: <repo>/data/raw). See data/README.md."""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DATA = Path(os.environ.get("CLL_DATA", REPO / "data" / "raw"))
CACHE = Path(os.environ.get("CLL_CACHE", REPO / "data" / "cache"))
RESULTS = REPO / "results"
MODELS = REPO / "models"
CONFIG = REPO / "config"


def step_dir(name):
    """Output folder for one pipeline step, e.g. step_dir('11_multicohort_loco')."""
    d = RESULTS / name
    d.mkdir(parents=True, exist_ok=True)
    return d


def write_json(step, filename, obj):
    """Write a result JSON into results/<step>/ (no timestamps inside, so reruns are byte-identical)."""
    import json
    p = step_dir(step) / filename
    p.write_text(json.dumps(obj, indent=2, default=float) + "\n")
    return p
