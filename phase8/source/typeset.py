"""Typst typesetting helpers shared by all poster concepts (Phase 8).
Units: inches. Page 48 x 36 in. Fonts: Gelasio (metric-compatible with Georgia) for
display serif, Liberation Sans (metric-compatible with Arial) for all scientific text."""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PH8 = HERE.parent
sys.path.insert(0, str(PH8 / "content"))
import content as T  # noqa: E402

FIG = PH8 / "figures"
SERIF, SANS = "Gelasio", "Liberation Sans"
INK, DEEP, TEAL, MUTED, RULE, BG = "#25323A", "#172E3B", "#48716F", "#59666D", "#C5CDCE", "#FAFAF8"


def md(s: str) -> str:
    """Convert shared mini-markup to Typst markup with escaping."""
    ph = []

    def keep(m):
        ph.append(m.group(1)); return f"\x00{len(ph) - 1}\x00"
    s = re.sub(r"\[\[(.+?)\]\]", keep, s)
    for ch in ["\\", "#", "$", "@", "<", ">", "[", "]", "`", "~"]:
        s = s.replace(ch, "\\" + ch)
    s = re.sub(r"\^\{(.+?)\}", r"#super[\1]", s)
    s = re.sub(r"\x00(\d+)\x00",
               lambda m: f'#box(fill: rgb("#FDE2D3"), outset: (y: 4pt), inset: (x: 4pt))[#text(fill: rgb("#A33A00"))[{esc(ph[int(m.group(1))])}]]',
               s)
    return s


def esc(s):
    for ch in ["\\", "#", "$", "@", "<", ">", "[", "]", "*", "_"]:
        s = s.replace(ch, "\\" + ch)
    return s


def preamble(body_pt=27, bg=BG, sans_title=False):
    return f"""
#set page(width: 48in, height: 36in, margin: 0in, fill: rgb("{bg}"))
#set text(font: "{SANS}", size: {body_pt}pt, fill: rgb("{INK}"), lang: "en", hyphenate: false)
#set par(leading: 0.48em, spacing: 0.62em, justify: false)
#let ink = rgb("{INK}")
#let deep = rgb("{DEEP}")
#let teal = rgb("{TEAL}")
#let muted = rgb("{MUTED}")
#let rule = rgb("{RULE}")
#let at(x, y, w, body) = place(top + left, dx: x * 1in, dy: y * 1in, block(width: w * 1in, body))
#let hd(t, size: 50pt) = block(above: 0pt, below: 0.45em)[#text(font: "{SANS if sans_title else SERIF}", size: size, fill: deep, weight: {"\"bold\"" if sans_title else "\"regular\""})[#t]]
#let tick() = block(above: 0pt, below: 0.28in, line(length: 1.1in, stroke: 3pt + teal))
#let sub(t) = text(weight: "bold", fill: teal)[#t]
#let cap(t) = block(above: 0.16in)[#text(size: 22pt, style: "italic", fill: muted)[#t]]
"""


def fig(name, w):
    return f'#image("{(FIG / (name + ".svg")).as_posix()}", width: {w}in)'


# ---------------------------------------------------------------- section bodies
def abstract(size=27):
    parts = [f"#text(weight: \"bold\")[{md(h)}] {md(b)}" for h, b in T.ABSTRACT]
    return f"#text(size: {size}pt)[" + "\n\n".join(parts) + "]"


def methods(size=27, runin=True):
    if runin:
        parts = [f"#sub[{md(h)}.] {md(b)}" for h, b in T.METHODS]
    else:
        parts = [f"#sub[{md(h)}] \\\n{md(b)}" for h, b in T.METHODS]
    return f"#text(size: {size}pt)[" + "\n\n".join(parts) + "]"


def bullets(items, size=27):
    return f"#text(size: {size}pt)[" + "\n\n".join(md(i) for i in items) + "]"


def glossary(size=24, cols=2):
    cells = ", ".join(f"[#text(weight: \"bold\")[{md(k)}:] {md(v)}]" for k, v in T.GLOSSARY)
    return (f"#text(size: {size}pt)[#grid(columns: {cols}, column-gutter: 0.5in, row-gutter: 0.14in, {cells})]")


def references(size=22, cols=2):
    items = ", ".join(f"[{md(r)}]" for r in T.REFERENCES)
    return (f"#text(size: {size}pt)[#set par(hanging-indent: 0.4in, leading: 0.4em)\n"
            f"#grid(columns: {cols}, column-gutter: 0.6in, row-gutter: 0.14in, {items})]")


def ack(size=22):
    return f"#text(size: {size}pt)[#set par(leading: 0.42em)\n{md(T.ACK)}]"


def word_counts():
    strip = lambda s: re.sub(r"[_*^{}\[\]]", "", s)
    wc = lambda s: len(strip(s).split())
    return {
        "title_block": wc(T.TITLE + " " + T.SUBTITLE + " " + T.AUTHORS + " " + T.AFFIL),
        "hook": wc(T.HOOK), "research_question": wc(T.QUESTION),
        "abstract": sum(wc(h + " " + b) for h, b in T.ABSTRACT),
        "methods": sum(wc(h + " " + b) for h, b in T.METHODS),
        "results": sum(wc(x) for x in T.RESULTS_A + T.RESULTS_B) + wc(T.RESULTS_A_HEAD + T.RESULTS_B_HEAD),
        "glossary": sum(wc(k + " " + v) for k, v in T.GLOSSARY),
        "conclusions_total": sum(wc(x) for x in T.CONCLUSIONS) + wc(T.CALIB_NOTE) + wc(T.COMMUNITY) + wc(T.FUTURE),
        "references": sum(wc(r) for r in T.REFERENCES), "acknowledgements": wc(T.ACK),
        "captions": {k: wc(v) for k, v in T.CAPTIONS.items()},
    }
