"""GEO series-matrix reader and probe -> gene collapse (rule of legacy/june2026_pipeline/02_process_expression.py:
first symbol of the annotation's 'Gene symbol' field, median over probes per gene)."""
import gzip
import re
import numpy as np
import pandas as pd
from .paths import DATA


def read_series_matrix(filename):
    """Returns (expression DataFrame probes x samples, sample-characteristics DataFrame samples x fields)."""
    meta, rows, header = {}, [], None
    with gzip.open(DATA / filename, "rt", encoding="utf-8", errors="ignore") as f:
        in_table = False
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True; continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                parts = [p.strip('"') for p in line.split("\t")]
                if header is None:
                    header = parts
                else:
                    rows.append(parts)
            elif line.startswith("!Sample_"):
                parts = [p.strip('"') for p in line.split("\t")]
                key = parts[0][len("!Sample_"):]
                meta.setdefault(key, []).append(parts[1:])
    X = pd.DataFrame(rows, columns=header).set_index("ID_REF").apply(pd.to_numeric, errors="coerce")
    ch = {}
    for vals in meta.get("characteristics_ch1", []):
        for i, v in enumerate(vals):
            if ": " in v:
                k, val = v.split(": ", 1)
                ch.setdefault(k.strip().lower(), [None] * len(vals))[i] = val.strip()
    S = pd.DataFrame(ch, index=meta["geo_accession"][0])
    for k in ("title", "source_name_ch1", "platform_id"):
        if k in meta:
            S[k] = meta[k][0]
    return X, S


def _clean_symbol(value):
    if value is None:
        return None
    s = str(value).strip()
    if s.lower() in {"", "na", "nan", "---"}:
        return None
    s = re.split(r"\s*///\s*|\s*//\s*|\s*\|\s*|;\s*|,\s*", s)[0].replace(" ", "")
    return s or None


def probe_to_gene(annot_file, all_symbols=False):
    """probe_id -> gene symbol from a GEO .annot.gz file. all_symbols=True maps a probe annotated "A///B" to
    both genes (rule used by the registered WP2a on Dec 2); default keeps the first symbol (June 2026 pipeline)."""
    rec, header = {}, None
    with gzip.open(DATA / annot_file, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("ID\t"):
                header = line.rstrip("\n").split("\t"); gi = header.index("Gene symbol"); continue
            if header is None or line.startswith(("!", "#")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) > gi:
                if all_symbols:
                    syms = [x.strip() for x in re.split(r"\s*///\s*", parts[gi]) if x.strip() and x.strip() != "---"]
                    if syms:
                        rec[parts[0]] = syms
                else:
                    sym = _clean_symbol(parts[gi])
                    if sym:
                        rec[parts[0]] = sym
    s = pd.Series(rec, name="gene_symbol")
    return s.explode() if all_symbols else s


def gene_matrix(series_file, annot_file, all_symbols=False):
    """Patients x genes (median over probes), plus sample characteristics."""
    X, S = read_series_matrix(series_file)
    m = probe_to_gene(annot_file, all_symbols=all_symbols)
    m = m[m.index.isin(X.index)]
    Xg = X.loc[m.index].set_axis(m.values, axis=0).groupby(level=0).median()
    return Xg.T, S
