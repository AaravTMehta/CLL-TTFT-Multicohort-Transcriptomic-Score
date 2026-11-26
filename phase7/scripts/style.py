"""Shared visual style, palette and export helpers for HOSA Phase 7 figures.

Design rules (Nature research figure guide): 183 mm double-column width,
sans-serif (Arial/Helvetica; Liberation Sans is the metric-compatible
substitute used when Arial is not installed), 8 pt bold upright lowercase
panel labels, other text 5-7 pt, editable text in vector output (TrueType 42
embedding in PDF, live text in SVG), black text, thin axes, RGB colour.
"""
from __future__ import annotations

import re
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
MM = 1 / 25.4  # inches per millimetre

# ---------------------------------------------------------------- palette
# Okabe-Ito colour-blind-safe palette; one colour per concept, used everywhere.
C = {
    "clinical": "#7A7A7A",   # neutral grey: clinical-only (age + IGHV)
    "molecular": "#0072B2",  # blue: molecular-only (29-gene RNA-seq)
    "combined": "#009E73",   # bluish green: combined clinical + molecular
    "high": "#D55E00",       # vermilion: high-risk group
    "low": "#0072B2",        # blue: low-risk group
    "studyA": "#3B3B3B",     # dark grey frame for Study A elements
    "studyB": "#3B3B3B",
    "event": "#3B3B3B",
    "censored": "#D9D9D9",
    "ref": "#9A9A9A",        # reference lines
    "future": "#9A9A9A",     # unvalidated / future elements (dashed)
    "light": "#F2F2F2",
}
MODEL_LABEL = {"clinical": "Clinical only (age + IGHV)",
               "molecular": "Molecular only (29 genes)",
               "combined": "Combined (age + IGHV + 29 genes)"}

FONT_STACK = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]


def set_style(scale: float = 1.0) -> None:
    """Publication style. `scale` multiplies all font sizes and line widths
    (scale ~4-5 is used for 48 x 36 inch poster versions)."""
    s = scale
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": FONT_STACK,
        "font.size": 6.5 * s,
        "axes.titlesize": 7 * s,
        "axes.titleweight": "normal",
        "axes.labelsize": 6.5 * s,
        "xtick.labelsize": 6 * s,
        "ytick.labelsize": 6 * s,
        "legend.fontsize": 6 * s,
        "axes.linewidth": 0.5 * s,
        "xtick.major.width": 0.5 * s,
        "ytick.major.width": 0.5 * s,
        "xtick.major.size": 2.5 * s,
        "ytick.major.size": 2.5 * s,
        "xtick.minor.size": 1.5 * s,
        "ytick.minor.size": 1.5 * s,
        "xtick.major.pad": 2 * s,
        "ytick.major.pad": 2 * s,
        "lines.linewidth": 1.0 * s,
        "patch.linewidth": 0.5 * s,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "black",
        "axes.labelcolor": "black",
        "text.color": "black",
        "xtick.color": "black",
        "ytick.color": "black",
        "axes.facecolor": "white",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "legend.frameon": False,
        "legend.handlelength": 1.4,
        "axes.titlepad": 3 * s,
        "axes.labelpad": 2 * s,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "mathtext.default": "regular",
        "axes.unicode_minus": True,
    })


def panel_label(fig, ax_or_xy, letter, scale=1.0, dx=-0.0, dy=0.0):
    """Bold lowercase 8 pt panel label at the top-left corner of an axes
    bounding box (figure coordinates), or at explicit (x, y)."""
    if isinstance(ax_or_xy, tuple):
        x, y = ax_or_xy
    else:
        bb = ax_or_xy.get_position()
        x, y = bb.x0 + dx, bb.y1 + dy
    fig.text(x, y, letter, fontsize=8 * scale, fontweight="bold",
             ha="left", va="bottom")


def _fix_svg_fonts(path: Path) -> None:
    txt = path.read_text()
    txt = re.sub(r"font-family:\s*'?Liberation Sans'?",
                 "font-family: Arial, Helvetica, 'Liberation Sans', sans-serif", txt)
    txt = re.sub(r"font:([^;\"]*?)'Liberation Sans'",
                 r"font:\1Arial, Helvetica, 'Liberation Sans', sans-serif", txt)
    path.write_text(txt)


def export(fig, stem: str, outdir: Path, dpi: int = 600, formats=("pdf", "svg", "png")):
    outdir.mkdir(parents=True, exist_ok=True)
    meta = {"Creator": "HOSA CLL Phase 7 figure scripts (matplotlib)"}
    paths = []
    for fmt in formats:
        p = outdir / f"{stem}.{fmt}"
        kw = dict(dpi=dpi) if fmt == "png" else {}
        if fmt == "pdf":
            kw["metadata"] = meta
        fig.savefig(p, **kw)
        if fmt == "svg":
            _fix_svg_fonts(p)
        paths.append(p)
    return paths


def export_panel(fig, ax_list, stem, outdir, pad_mm=1.5, dpi=600):
    """Export a sub-region of a composed figure (one panel) as PDF/SVG/PNG."""
    from matplotlib.transforms import Bbox
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    boxes = [a.get_tightbbox(r) for a in ax_list]
    bb = Bbox.union(boxes).transformed(fig.dpi_scale_trans.inverted())
    pad = pad_mm * MM
    bb = Bbox.from_extents(bb.x0 - pad, bb.y0 - pad, bb.x1 + pad, bb.y1 + pad)
    outdir.mkdir(parents=True, exist_ok=True)
    for fmt in ("pdf", "svg", "png"):
        p = outdir / f"{stem}.{fmt}"
        fig.savefig(p, bbox_inches=bb, dpi=dpi if fmt == "png" else None)
        if fmt == "svg":
            _fix_svg_fonts(p)


def fmt_p(p: float) -> str:
    if p < 1e-4:
        m, e = f"{p:.1e}".split("e")
        return f"P = {m} × 10$^{{{int(e)}}}$"
    if p < 0.001:
        return f"P = {p:.5f}"
    return f"P = {p:.4f}" if p < 0.01 else f"P = {p:.3f}"
