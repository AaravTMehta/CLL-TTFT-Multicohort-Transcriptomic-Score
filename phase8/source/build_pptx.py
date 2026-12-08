"""Editable PowerPoint master (48 x 36 in) generated from the same layout as the Typst PDF.
Text: native, editable text boxes (Georgia for display serif, Arial for scientific text).
Figures: vector SVG embedded (Office 2016+ svgBlip) with a 300-dpi PNG fallback.
Positions come from Typst-measured coordinates in final/poster_<variant>_layout.json."""
import json
import re
import sys
from pathlib import Path

from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.opc.package import Part
from pptx.opc.packuri import PackURI
from pptx.util import Inches, Pt
from PIL import Image

from typeset import T, PH8, FIG, INK, DEEP, TEAL, MUTED, RULE, BG

SERIF_P, SANS_P = "Georgia", "Arial"
FINAL = PH8 / "final"
SVG_EXT = "{96DAC541-7B7A-43D3-8B79-37D633B846F1}"
NS_A = "http://schemas.openxmlformats.org/drawingml/2006/main"
NS_R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
NS_SVG = "http://schemas.microsoft.com/office/drawing/2016/SVG/main"
PLACEHOLDER = "A33A00"


def rgb(h):
    return RGBColor.from_string(h.lstrip("#"))


def runs(s):
    """Parse mini-markup into runs: (text, bold, italic, superscript, placeholder)."""
    out = []
    tokens = re.split(r"(\*[^*]+\*|_[^_]+_|\^\{[^}]+\}|\[\[[^\]]+\]\])", s)
    for t in tokens:
        if not t:
            continue
        if t.startswith("*") and t.endswith("*") and len(t) > 2:
            out.append((t[1:-1], True, False, False, False))
        elif t.startswith("_") and t.endswith("_") and len(t) > 2:
            out.append((t[1:-1], False, True, False, False))
        elif t.startswith("^{"):
            out.append((t[2:-1], False, False, True, False))
        elif t.startswith("[["):
            out.append((t[2:-2], True, False, False, True))
        else:
            out.append((t, False, False, False, False))
    return out


def add_runs(p, s, size, color=INK, serif=False, bold=False, italic=False, color_override=None):
    for text, b, i, sup, ph in runs(s):
        r = p.add_run(); r.text = text
        f = r.font; f.name = SERIF_P if serif else SANS_P; f.size = Pt(size)
        f.bold = bold or b; f.italic = italic or i
        f.color.rgb = rgb(PLACEHOLDER if ph else (color_override or color))
        if sup:
            r._r.get_or_add_rPr().set("baseline", "30000")


def textbox(slide, x, y, w, h, name=None):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(max(h, 0.3)))
    tf = tb.text_frame; tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.TOP
    if name:
        tb.name = name
    return tf


def para(tf, first, space_after=0.6, size=25, line=1.0):
    p = tf.paragraphs[0] if first else tf.add_paragraph()
    p.alignment = PP_ALIGN.LEFT
    p.space_after = Pt(space_after * size)
    p.line_spacing = line
    return p


def add_svg_picture(slide, name, x, y, w):
    png = FIG / f"{name}.png"; svg = FIG / f"{name}.svg"
    W, H = Image.open(png).size
    h = w * H / W
    pic = slide.shapes.add_picture(str(png), Inches(x), Inches(y), Inches(w), Inches(h))
    pic.name = name
    # attach SVG original (vector) via the Office 2016 svgBlip extension
    part = Part(PackURI(f"/ppt/media/{name}.svg"), "image/svg+xml", slide.part.package, svg.read_bytes())
    rid = slide.part.relate_to(part, "http://schemas.openxmlformats.org/officeDocument/2006/relationships/image")
    blip = pic._element.find(f".//{{{NS_A}}}blip")
    ext_lst = etree.SubElement(blip, f"{{{NS_A}}}extLst")
    ext = etree.SubElement(ext_lst, f"{{{NS_A}}}ext"); ext.set("uri", SVG_EXT)
    sb = etree.SubElement(ext, f"{{{NS_SVG}}}svgBlip", nsmap={"asvg": NS_SVG}); sb.set(f"{{{NS_R}}}embed", rid)
    return h


def line(slide, x0, y0, x1, y1, color, pt):
    """Hairline rule drawn as a thin filled rectangle (no theme line effects)."""
    hgt = pt / 72
    r = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x0), Inches(y0 - hgt / 2), Inches(x1 - x0), Inches(hgt))
    r.fill.solid(); r.fill.fore_color.rgb = rgb(color); r.line.fill.background(); r.shadow.inherit = False
    r.name = "rule"
    return r


def build(variant="strict"):
    lay = json.loads((FINAL / f"poster_{variant}_layout.json").read_text())
    pos = {p["id"]: p for p in lay["positions"]}
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(48), Inches(36)
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    bg = slide.background.fill; bg.solid(); bg.fore_color.rgb = rgb(BG)

    for fl in lay["flows"]:
        items = fl["items"]
        for k, it in enumerate(items):
            p0 = pos[it["id"]]
            x, y = p0["x"], p0["y"]
            nxt = pos[items[k + 1]["id"]]["y"] if k + 1 < len(items) else None
            w = fl["w"]
            h = (nxt - y) if nxt else 3.0
            kind = it["kind"]
            if kind == "end":
                continue
            if kind == "head":
                line(slide, x, y, x + 1.1, y, TEAL, 3)
                tf = textbox(slide, x, y + 0.12, w, 1.0, f"heading {it['text']}")
                add_runs(para(tf, True, 0, 52), it["text"], 52, DEEP, serif=True)
            elif kind == "subhead":
                tf = textbox(slide, x, y, w, 0.6, "subheading")
                p = para(tf, True, 0, it.get("size", 30))
                add_runs(p, it["text"], it.get("size", 30), DEEP, bold=True)
                if it.get("tag"):
                    add_runs(p, "   " + it["tag"], 24, TEAL, italic=True)
            elif kind in ("paras", "leadparas"):
                tf = textbox(slide, x, y, w, h, f"text {it['id']}")
                for j, item in enumerate(it["items"]):
                    p = para(tf, j == 0, 0.38, it["size"], 0.93)
                    if kind == "leadparas":
                        lead, body = item
                        lead = lead if lead.endswith(".") else lead + "."
                        add_runs(p, lead + " ", it["size"], bold=True,
                                 color_override=None if it.get("lead") == "bold" else TEAL)
                        add_runs(p, body, it["size"])
                    else:
                        add_runs(p, item, it["size"])
            elif kind == "fig":
                fh = add_svg_picture(slide, it["name"], x, y, it["w"])
                if it.get("cap"):
                    tf = textbox(slide, x, y + fh + 0.12, it["w"], 0.9, f"caption {it['name']}")
                    add_runs(para(tf, True, 0, 22), it["cap"], 22, MUTED, italic=True)
            elif kind == "glossbox":
                bx, by = fl["x"], y - 0.24
                bh = nxt - by
                box = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(bx), Inches(by), Inches(w), Inches(bh))
                box.fill.solid(); box.fill.fore_color.rgb = rgb("#EEF2F1"); box.line.fill.background(); box.shadow.inherit = False
                box.name = "glossary panel"
                tf = textbox(slide, bx + 0.28, y, w - 0.56, bh - 0.4, "glossary")
                add_runs(para(tf, True, 0.3, 25), "Reading the statistics", 25, DEEP, bold=True)
                for kk, vv in T.GLOSSARY:
                    p = para(tf, False, 0.25, 24, 0.93)
                    add_runs(p, kk + ": ", 24, bold=True); add_runs(p, vv, 24)
            elif kind == "raw":
                pp = it.get("pp")
                if not pp:
                    continue
                if pp.get("refs"):
                    half = (w - 0.6) / 2
                    for col in (0, 1):
                        tf = textbox(slide, x + col * (half + 0.6), y, half, 3.0, f"references col {col + 1}")
                        for j, ref in enumerate(T.REFERENCES[col::2]):
                            p = para(tf, j == 0, 0.35, pp["size"], 0.95)
                            add_runs(p, ref, pp["size"])
                    continue
                tf = textbox(slide, x, y, w, h, None)
                for j, line_txt in enumerate(pp["text"].split("\n")):
                    p = para(tf, j == 0, 0, pp["size"], 0.92 if pp.get("serif") else 1.0)
                    add_runs(p, line_txt, pp["size"], pp.get("color", INK), serif=pp.get("serif", False))
    line(slide, 1, 6.4, 47, 6.4, RULE, 1.2)
    foot = [p for p in lay["positions"] if p["id"].startswith("refs.0")][0]["y"] - 0.3
    line(slide, 1, foot, 47, foot, RULE, 1.2)
    tf = textbox(slide, 1, 35.45, 30, 0.3, "draft note")
    add_runs(para(tf, True, 0, 14), "Draft for student and advisor review · highlighted placeholders must be resolved "
             "before submission", 14, MUTED)
    out = FINAL / f"poster_{variant}_editable.pptx"
    prs.save(out)
    return out


if __name__ == "__main__":
    for v in (sys.argv[1:] or ["strict", "composite"]):
        print("wrote", build(v))
