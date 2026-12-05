"""Tolerance check for reruns on another machine (`make check-numeric`).

tools/check_reproduction.py demands byte-identical outputs, which holds on the original environment (Python 3.13.18,
Linux x86-64, pinned packages). On another machine the maths library can round the last printed digit differently, so
that strict check reports differences even when every number agrees. This script compares every regenerated output
with the committed version (git HEAD) number by number: JSON numbers, numeric CSV/TSV cells and NPY arrays must agree to
an absolute and relative tolerance of 1e-8 (outputs are printed with about 10 significant digits); PNG figures must be
pixel-identical; text must be identical. SHA256SUMS files are skipped (they hash the CSV/JSON files they sit beside,
which are compared directly). Exit code 0 = reproduced within tolerance.
Usage: python tools/check_numeric.py [repo]"""
import io, json, subprocess, sys
import numpy as np
import pandas as pd
from PIL import Image

repo = sys.argv[1] if len(sys.argv) > 1 else "."
RTOL, ATOL = 1e-8, 1e-8
git = lambda *a: subprocess.run(["git", "-C", repo, *a], capture_output=True).stdout
files = git("ls-files", "results", "models", "docs/figures").decode().split()
worst, bad, n_num = 0.0, [], 0


def walk(a, b, path):
    global worst, n_num
    if isinstance(a, dict):
        if set(a) != set(b): bad.append(f"{path}: keys differ"); return
        for k in a: walk(a[k], b[k], f"{path}.{k}")
    elif isinstance(a, list):
        if len(a) != len(b): bad.append(f"{path}: length differs"); return
        for i, (x, y) in enumerate(zip(a, b)): walk(x, y, f"{path}[{i}]")
    elif isinstance(a, (int, float)) and not isinstance(a, bool) and isinstance(b, (int, float)):
        n_num += 1
        if a != b:
            d = abs(a - b) / max(abs(a), abs(b), ATOL)
            worst = max(worst, d)
            if not np.isclose(a, b, rtol=RTOL, atol=ATOL): bad.append(f"{path}: {a} vs {b}")
    elif a != b:
        bad.append(f"{path}: {a!r} vs {b!r}")


byte_same = 0
for f in files:
    old = git("show", f"HEAD:{f}")
    try:
        new = open(f"{repo}/{f}", "rb").read()
    except FileNotFoundError:
        bad.append(f"{f}: not regenerated"); continue
    if old == new:
        byte_same += 1; continue
    if f.endswith("SHA256SUMS"):
        continue
    if f.endswith(".json"):
        walk(json.loads(old), json.loads(new), f)
    elif f.endswith((".csv", ".tsv")):
        sep = "\t" if f.endswith(".tsv") else ","
        a, b = pd.read_csv(io.BytesIO(old), sep=sep), pd.read_csv(io.BytesIO(new), sep=sep)
        if a.shape != b.shape or list(a.columns) != list(b.columns): bad.append(f"{f}: shape/columns differ"); continue
        for c in a.columns:
            if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
                x, y = a[c].to_numpy(float), b[c].to_numpy(float); n_num += len(x)
                ok = np.isclose(x, y, rtol=RTOL, atol=ATOL, equal_nan=True)
                with np.errstate(invalid="ignore", divide="ignore"):
                    r = np.nanmax(np.abs(x - y) / np.maximum(np.maximum(np.abs(x), np.abs(y)), ATOL)) if len(x) else 0
                worst = max(worst, float(np.nan_to_num(r)))
                if not ok.all(): bad.append(f"{f}:{c}: {int((~ok).sum())} cells beyond tolerance")
            elif not a[c].equals(b[c]): bad.append(f"{f}:{c}: text differs")
    elif f.endswith(".npy"):
        x, y = np.load(io.BytesIO(old)), np.load(io.BytesIO(new)); n_num += x.size
        if x.shape != y.shape or not np.allclose(x, y, rtol=RTOL, atol=ATOL): bad.append(f"{f}: array differs")
        else: worst = max(worst, float(np.max(np.abs(x - y) / np.maximum(np.abs(x), ATOL))))
    elif f.endswith(".png"):
        p, q = (np.asarray(Image.open(io.BytesIO(z)).convert("RGBA")) for z in (old, new))
        if p.shape != q.shape or not np.array_equal(p, q): bad.append(f"{f}: image pixels differ")
    else:
        bad.append(f"{f}: bytes differ (not a numeric file)")

print(f"files: {len(files)} | byte-identical: {byte_same} | numbers compared in changed files: {n_num}")
print(f"largest relative difference: {worst:.2e} (tolerance {RTOL:.0e})")
print("RESULT:", "ALL MATCH" if not bad else f"{len(bad)} PROBLEM(S)")
for b in bad[:60]: print("  ", b)
sys.exit(1 if bad else 0)
