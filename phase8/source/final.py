"""Phase 8 final poster (refined Concept A, scientific editorial).

One layout description drives two outputs:
  * Typst -> vector 48 x 36 in PDF (authoritative submission render; live text, vector figures)
  * PowerPoint (.pptx) editable master at the same size: native text boxes positioned from
    Typst-measured coordinates; figures as 300-dpi images with SVG/PDF originals supplied.
Variants: 'strict' (5 individually countable images) and 'composite' (pending advisor approval).
"""
import json
import re
import subprocess
import sys
from pathlib import Path

import typst

from typeset import T, md, preamble, glossary, references, ack, PH8, FIG, SERIF, SANS, INK, DEEP, TEAL, MUTED, RULE, BG

FINAL = PH8 / "final"
FINAL.mkdir(exist_ok=True)

# ------------------------------------------------------------------ layout grid (inches)
L, C, R = (1.0, 12.0), (14.0, 20.0), (35.0, 12.0)
TOP = 6.85           # columns start
FOOT = 31.95         # footer rule
FIGS = {
    "strict": {"design": "F1_design", "km_a": "F2_studyA_KM", "cindex": "F3_studyB_cindex",
               "calib": "F4_calibration", "framework": "F5_framework"},
    "composite": {"design": "F1_design", "km_a": "F2_studyA_KM", "cindex": "F3c_studyB_cindex_delta",
                  "calib": "F4c_calibration_accuracy", "framework": "F5_framework"},
}


class Flow:
    """A column of stacked elements placed at (x, y) with width w."""
    def __init__(self, fid, x, y, w):
        self.fid, self.x, self.y, self.w, self.items = fid, x, y, w, []

    def add(self, kind, **kw):
        kw["kind"] = kind
        kw["id"] = f"{self.fid}.{len(self.items)}.{kind}"
        self.items.append(kw)
        return self


def marker(eid):
    return (f'#context [#metadata((id: "{eid}", x: here().position().x / 1in, '
            f'y: here().position().y / 1in))<m>]\n')


def typ_item(it):
    k, m = it["kind"], marker(it["id"])
    if k == "head":
        return (f'#block(above: {it.get("above", 0)}in, below: 0in)[{m}#line(length: 1.1in, stroke: 3pt + teal)\n'
                f'#v(0.12in)\n#text(font: "{SERIF}", size: 52pt, fill: deep)[{it["text"]}]\n#v(0.26in)]')
    if k == "subhead":
        tag = f' #h(0.25in) #text(size: 24pt, style: "italic", weight: "regular", fill: teal)[{md(it["tag"])}]' if it.get("tag") else ""
        return (f'#block(above: {it.get("above", 0)}in, below: 0.2in)[{m}#text(size: {it.get("size", 30)}pt, '
                f'weight: "bold", fill: deep)[{md(it["text"])}]{tag}]')
    if k == "paras":
        body = "\n\n".join(md(p) for p in it["items"])
        return f'#block(above: {it.get("above", 0)}in, below: 0in)[{m}#text(size: {it["size"]}pt)[{body}]]'
    if k == "leadparas":   # abstract / methods: bold (or teal) lead-in
        sty = 'weight: "bold"' if it.get("lead") == "bold" else 'weight: "bold", fill: teal'
        body = "\n\n".join(f'#text({sty})[{md(h)}{"" if h.endswith(".") else "."}] {md(b)}' for h, b in it["items"])
        return f'#block(above: {it.get("above", 0)}in, below: 0in)[{m}#text(size: {it["size"]}pt)[{body}]]'
    if k == "fig":
        cap = (f'#block(above: 0.12in)[#text(size: 22pt, style: "italic", fill: muted)[{md(it["cap"])}]]'
               if it.get("cap") else "")
        return (f'#block(above: {it.get("above", 0)}in, below: 0in)[{m}'
                f'#image("{(FIG / (it["name"] + ".svg")).as_posix()}", width: {it["w"]}in)\n{cap}]')
    if k == "glossbox":
        return (f'#block(above: {it.get("above", 0)}in, below: 0in, fill: rgb("#EEF2F1"), inset: (x: 0.28in, y: 0.24in), '
                f'width: 100%)[{m}#text(size: 25pt, weight: "bold", fill: deep)[Reading the statistics]\n#v(0.08in)\n'
                f'{glossary(24, 1)}]')
    if k == "end":
        return f'#block(above: 0in, below: 0in)[{m}]'
    if k == "raw":
        return f'#block(above: {it.get("above", 0)}in, below: 0in)[{m}{it["typ"]}]'
    raise ValueError(k)


def build(variant="strict", draft=True):
    F = FIGS[variant]
    flows = []
    # ---- header
    hdr = Flow("hdr", 1.0, 0.8, 28.5)
    hdr.add("raw", pp=dict(text=T.TITLE, serif=True, size=132, color=DEEP), typ=f'#text(font: "{SERIF}", size: 132pt, fill: deep)[{md(T.TITLE)}]')
    hdr.add("raw", above=0.72, pp=dict(text=T.SUBTITLE.replace("Prognosis, ", "Prognosis,\n"), serif=True, size=50, color=INK), typ=(f'#block(width: 27.5in)[#set par(leading: 0.32em)\n#text(font: "{SERIF}", size: 50pt, '
                                     f'fill: ink)[{md(T.SUBTITLE).replace("Prognosis, ", "Prognosis, #linebreak()")}]]'))
    hdr.add("raw", above=0.5, pp=dict(text="*" + T.AUTHORS + "*", size=32, color=INK), typ=f'#text(size: 32pt, weight: "bold")[{md(T.AUTHORS)}]')
    hdr.add("raw", above=0.14, pp=dict(text=T.AFFIL, size=28, color=MUTED), typ=f'#text(size: 28pt, fill: muted)[{md(T.AFFIL)}]')
    flows.append(hdr)
    q = Flow("q", 31.05, 0.95, 15.95)
    q.add("raw", pp=dict(text=T.HOOK, size=29, color=INK), typ=f'#text(size: 29pt)[{md(T.HOOK)}]')
    q.add("raw", above=0.55, pp=dict(text="Research Question", serif=True, size=46, color=TEAL), typ=f'#text(font: "{SERIF}", size: 46pt, fill: teal)[Research Question]')
    q.add("raw", above=0.3, pp=dict(text=T.QUESTION, serif=True, size=34, color=DEEP), typ=f'#text(font: "{SERIF}", size: 34pt, fill: deep)[#set par(leading: 0.38em)\n{md(T.QUESTION)}]')
    flows.append(q)
    # ---- left: abstract, methods, figure 1
    lf = Flow("left", L[0], TOP, L[1])
    lf.add("head", text="Abstract")
    lf.add("leadparas", size=25, lead="bold", items=T.ABSTRACT)
    lf.add("head", text="Methods", above=0.45)
    lf.add("leadparas", size=25, lead="teal", items=T.METHODS)
    flows.append(lf)
    f1 = Flow("fig1", L[0], 24.95, L[1])
    f1.add("fig", name=F["design"], w=11.6, cap=T.CAPTIONS["design"])
    flows.append(f1)
    # ---- center: results
    cr = Flow("res", C[0], TOP, C[1]); cr.add("head", text="Results"); flows.append(cr)
    a_head = Flow("resA_h", C[0], 8.85, C[1])
    a_head.add("subhead", text=T.RESULTS_A_HEAD, tag="Pre-existing model; nested re-test 2026–27")
    flows.append(a_head)
    flows.append(Flow("resA_fig", C[0], 9.75, 12.4).add("fig", name=F["km_a"], w=12.4, cap=T.CAPTIONS["km_a"]))
    flows.append(Flow("resA_txt", C[0] + 12.4 + 0.55, 9.9, C[1] - 12.4 - 0.55).add("paras", size=26, items=T.RESULTS_A))
    b_head = Flow("resB_h", C[0], 21.05, C[1])
    b_head.add("subhead", text=T.RESULTS_B_HEAD, tag="New 2026–27 analysis")
    flows.append(b_head)
    bt = Flow("resB_txt", C[0], 21.95, C[1] - 12.4 - 0.55)
    bt.add("paras", size=26, items=T.RESULTS_B)
    bt.add("glossbox", above=0.4)
    flows.append(bt)
    flows.append(Flow("resB_fig", C[0] + C[1] - 12.4, 21.85, 12.4).add("fig", name=F["cindex"], w=12.4,
                                                                          cap=T.CAPTIONS["cindex_c" if variant == "composite" else "cindex"]))
    # ---- right: conclusions
    rf = Flow("right", R[0], TOP, R[1])
    rf.add("head", text="Conclusions")
    rf.add("paras", size=25, items=T.CONCLUSIONS)
    rf.add("fig", above=0.2, name=F["calib"], w=11.6, cap=T.CAPTIONS["calib_c" if variant == "composite" else "calib"])
    rf.add("subhead", above=0.3, text=T.COMMUNITY_HEAD)
    rf.add("paras", size=25, items=[T.COMMUNITY])
    rf.add("subhead", above=0.3, text=T.FUTURE_HEAD)
    rf.add("paras", size=25, items=[T.FUTURE])
    rf.add("fig", above=0.2, name=F["framework"], w=11.6, cap=T.CAPTIONS["framework"])
    flows.append(rf)
    # ---- footer
    fr = Flow("refs", 1.0, FOOT + 0.3, 29.6)
    fr.add("raw", pp=dict(text="References", serif=True, size=36, color=DEEP), typ=f'#text(font: "{SERIF}", size: 36pt, fill: deep)[References]')
    fr.add("raw", above=0.12, pp=dict(refs=True, size=24), typ=references(24, 2))
    flows.append(fr)
    fa = Flow("ack", 31.2, FOOT + 0.3, 15.8)
    fa.add("raw", pp=dict(text="Acknowledgements", serif=True, size=36, color=DEEP), typ=f'#text(font: "{SERIF}", size: 36pt, fill: deep)[Acknowledgements]')
    fa.add("raw", above=0.12, pp=dict(text=T.ACK, size=24, color=INK), typ=ack(24))
    flows.append(fa)

    src = preamble(25, bg=BG)
    for fl in flows:
        fl.add("end")
        body = "\n".join(typ_item(it) for it in fl.items)
        src += f"\n#place(top + left, dx: {fl.x}in, dy: {fl.y}in, block(width: {fl.w}in)[\n{body}\n])\n"
    src += f'#place(top + left, dx: 1in, dy: 6.4in, line(length: 46in, stroke: 1.2pt + rule))\n'
    src += f'#place(top + left, dx: 1in, dy: {FOOT}in, line(length: 46in, stroke: 1.2pt + rule))\n'
    if draft:
        src += ('#place(top + left, dx: 1in, dy: 35.45in)[#text(size: 14pt, fill: muted)[Draft for student and advisor '
                'review · highlighted placeholders must be resolved before submission]]\n')
    return src, flows


def compile_variant(variant, draft=True):
    src, flows = build(variant, draft)
    stem = f"poster_{variant}"
    typ = FINAL / f"{stem}.typ"; typ.write_text(src)
    pdf = FINAL / f"{stem}.pdf"
    typst.compile(str(typ), output=str(pdf), root="/")
    pos = json.loads(typst.query(str(typ), "<m>", field="value", root="/"))
    (FINAL / f"{stem}_layout.json").write_text(json.dumps({"flows": [
        {"fid": f.fid, "x": f.x, "y": f.y, "w": f.w, "items": f.items} for f in flows], "positions": pos}, indent=1))
    return pdf


if __name__ == "__main__":
    for v in (sys.argv[1:] or ["strict", "composite"]):
        print("wrote", compile_variant(v))
