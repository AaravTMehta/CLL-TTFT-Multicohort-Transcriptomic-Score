"""Command-line option shared by the multicohort steps: --variant {full, composition_free}."""
import argparse
from .harmonize import VARIANTS, suffix


def parse(extra=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", choices=VARIANTS, default="full",
                    help="full = all shared genes (Model 3); composition_free = step-15 composition genes removed (Model 4)")
    for args, kw in (extra or []):
        ap.add_argument(*args, **kw)
    a = ap.parse_args()
    a.sfx = suffix(a.variant)
    return a
