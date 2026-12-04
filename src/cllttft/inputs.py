"""Input-file manifest (config/data_manifest.tsv) and SHA-256 verification."""
import hashlib
import pandas as pd
from .paths import CONFIG, DATA


def sha256(path, n=None):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:n] if n else h.hexdigest()


def manifest():
    return pd.read_csv(CONFIG / "data_manifest.tsv", sep="\t", comment="#")


def verify(required_only=False):
    """Returns a DataFrame with status per file: OK, MISSING or HASH_MISMATCH."""
    m = manifest()
    if required_only:
        m = m[m.required == "yes"]
    rows = []
    for _, r in m.iterrows():
        p = DATA / r.file
        if not p.exists():
            status = "MISSING"
        else:
            status = "OK" if sha256(p) == r.sha256 else "HASH_MISMATCH"
        rows.append({"file": r.file, "used_by": r.used_by, "required": r.required, "status": status})
    return pd.DataFrame(rows)


def require(*files):
    """Raise a clear error if any input is missing or altered."""
    m = manifest().set_index("file")
    for f in files:
        p = DATA / f
        if not p.exists():
            raise FileNotFoundError(f"Missing input {p}. See data/README.md for where to get it.")
        if sha256(p) != m.loc[f, "sha256"]:
            raise ValueError(f"{f}: SHA-256 does not match config/data_manifest.tsv")
