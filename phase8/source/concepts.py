"""Three poster concepts built from the same content and figures.
variant='strict'    -> five individually countable images
variant='composite' -> composite-rich version (pending advisor approval)"""
import sys
from pathlib import Path

import typst

from typeset import (T, md, fig, preamble, abstract, methods, bullets, glossary, references, ack,
                     SERIF, SANS, PH8)

OUT = PH8 / "concepts"


def header_A():
    return f"""
#at(1, 0.8, 28.5)[
  #text(font: "{SERIF}", size: 132pt, fill: deep)[{md(T.TITLE)}]
  #v(-0.05in)
  #block(width: 27.5in)[#set par(leading: 0.32em)
  #text(font: "{SERIF}", size: 48pt, fill: ink)[{md(T.SUBTITLE).replace("Prognosis, ", "Prognosis, \\ ")}]]
  #v(0.12in)
  #text(size: 31pt, weight: "bold")[{md(T.AUTHORS)}] \\
  #text(size: 28pt, fill: muted)[{md(T.AFFIL)}]
]
#at(30.6, 0.95, 16.4)[
  #block(inset: (left: 0.45in), stroke: (left: 4pt + teal))[
    #text(size: 29pt)[{md(T.HOOK)}]
    #v(0.22in)
    #text(font: "{SERIF}", size: 44pt, fill: teal)[Research Question]
    #v(-0.08in)
    #text(font: "{SERIF}", size: 33pt, fill: deep)[#set par(leading: 0.4em)
    {md(T.QUESTION)}]
  ]
]
#place(top + left, dx: 1in, dy: 6.35in, line(length: 46in, stroke: 1.2pt + rule))
"""


def footer(y=31.75, split=31.2):
    return f"""
#place(top + left, dx: 1in, dy: {y}in, line(length: 46in, stroke: 1.2pt + rule))
#at(1, {y + 0.3:.2f}, {split - 1.6:.2f})[#hd([References], size: 34pt) {references(24)}]
#at({split}, {y + 0.3:.2f}, {47 - split:.2f})[#hd([Acknowledgements], size: 34pt) {ack(24)}]
"""


def concept_A(variant="strict"):
    comp = variant == "composite"
    s = preamble(27) + header_A()
    # ---- left column: abstract + methods + Figure 1
    s += f"""
#at(1, 6.85, 12)[
  #tick() #hd([Abstract]) {abstract(25)}
  #v(0.38in)
  #tick() #hd([Methods]) {methods(25)}
]
#at(1, 24.35, 12)[ {fig("F1_design", 11.6)} #cap[{md(T.CAPTIONS["design"])}] ]
"""
    # ---- center column: results
    km_w, ci_w = 11.8, 11.8
    s += f"""
#at(14, 6.85, 20)[ #tick() #hd([Results]) ]
#at(14, 8.70, 20)[ #text(size: 30pt, weight: "bold", fill: deep)[{md(T.RESULTS_A_HEAD)}] ]
#at(14, 9.55, {km_w})[ {fig("F2_studyA_KM", km_w)} #cap[{md(T.CAPTIONS["km_a"])}] ]
#at({14 + km_w + 0.6}, 9.65, {20 - km_w - 0.6})[ {bullets(T.RESULTS_A, 26)} ]
#at(14, 20.10, 20)[ #text(size: 30pt, weight: "bold", fill: deep)[{md(T.RESULTS_B_HEAD)}] ]
#at(14, 21.00, {20 - ci_w - 0.6})[ {bullets(T.RESULTS_B, 26)}
  #v(0.35in)
  #block(fill: rgb("#EEF2F1"), inset: (x: 0.28in, y: 0.22in), width: 100%)[#text(size: 24pt, weight: "bold", fill: deep)[Reading the statistics] #v(0.05in) {glossary(24, 1)}] ]
#at({34 - ci_w}, 20.90, {ci_w})[ {fig("F3c_studyB_cindex_delta" if comp else "F3_studyB_cindex", ci_w)} #cap[{md(T.CAPTIONS["cindex"])}] ]
"""
    # ---- right column: conclusions, calibration, community, future
    s += f"""
#at(35, 6.85, 12)[
  #tick() #hd([Conclusions]) {bullets(T.CONCLUSIONS, 25)}
  #v(0.15in)
  {fig("F4c_calibration_accuracy" if comp else "F4_calibration", 11.6)}
  #cap[{md(T.CAPTIONS["calib"])}]
  #v(0.2in)
  #text(size: 30pt, weight: "bold", fill: deep)[{md(T.COMMUNITY_HEAD)}] \\
  #text(size: 25pt)[{md(T.COMMUNITY)}]
  #v(0.2in)
  #text(size: 30pt, weight: "bold", fill: deep)[{md(T.FUTURE_HEAD)}] \\
  #text(size: 25pt)[{md(T.FUTURE)}]
  #v(0.1in)
  {fig("F5_framework", 11.6)}
  #cap[{md(T.CAPTIONS["framework"])}]
]
"""
    s += footer()
    return s


def compile_concept(name, src):
    OUT.mkdir(exist_ok=True)
    typ = OUT / f"{name}.typ"
    typ.write_text(src)
    pdf = OUT / f"{name}.pdf"
    typst.compile(str(typ), output=str(pdf), root="/")
    return pdf




# ====================================================================== Concept B
def concept_B(variant="strict", k=0.86):
    """Results-led medical-conference poster: all-sans typography, full-width results band
    at eye level, compact supporting methods, prominent conclusions. Lower-band figures are
    previewed at {k:.0%} scale; they would be redrawn at native size if B were selected."""
    s = preamble(26, bg="#FFFFFF", sans_title=True)
    s += f"""
#at(1, 0.8, 29)[
  #block(below: 0.55in)[#text(size: 112pt, weight: "bold", fill: deep)[{md(T.TITLE)}]]
  #text(size: 42pt, fill: ink)[{md(T.SUBTITLE)}] \\
  #v(0.08in)
  #text(size: 30pt, weight: "bold")[{md(T.AUTHORS)}] #h(0.4in) #text(size: 27pt, fill: muted)[{md(T.AFFIL)}]
]
#at(31, 0.85, 16)[
  #block(fill: deep, inset: 0.4in, width: 100%)[#set text(fill: white)
    #text(size: 30pt, weight: "bold")[RESEARCH QUESTION] \\
    #v(0.05in)
    #text(size: 31pt)[{md(T.QUESTION)}]]
]
#at(1, 5.55, 46)[ #text(size: 28pt, fill: muted)[{md(T.HOOK)} {md(T.LOCAL)}] ]
#place(top + left, dx: 1in, dy: 6.55in, line(length: 46in, stroke: 1.5pt + rule))
#at(1, 6.75, 46)[ #hd([Results], size: 52pt) ]
#at(1, 8.2, 20)[ #text(size: 29pt, weight: "bold", fill: deep)[{md(T.RESULTS_A_HEAD)}] ]
#at(1, 9.0, 12.4)[ {fig("F2_studyA_KM", 12.4)} #cap[{md(T.CAPTIONS["km_a"])}] ]
#at(14.0, 9.1, 7.2)[ {bullets(T.RESULTS_A, 25)} ]
#at(22.6, 8.2, 24.4)[ #text(size: 29pt, weight: "bold", fill: deep)[{md(T.RESULTS_B_HEAD)}] ]
#at(22.6, 9.0, 12.4)[ {fig("F3c_studyB_cindex_delta" if variant == "composite" else "F3_studyB_cindex", 12.4)} #cap[{md(T.CAPTIONS["cindex"])}] ]
#at(35.6, 9.1, 11.4)[ {bullets(T.RESULTS_B, 25)} #v(0.25in) {glossary(24, 1)} ]
#place(top + left, dx: 1in, dy: 19.75in, line(length: 46in, stroke: 1.5pt + rule))
#at(1, 20.1, 10.6)[ #hd([Abstract], size: 44pt) {abstract(24)} ]
#at(12.3, 20.1, 11.2)[ #hd([Methods], size: 44pt) {methods(24)} ]
#at(24.2, 20.1, 10.2)[ {fig("F1_design", 11.6 * k)} #cap[{md(T.CAPTIONS["design"])}]
  #v(0.15in) {fig("F5_framework", 11.6 * k)} #cap[{md(T.CAPTIONS["framework"])}] ]
#at(35.5, 20.1, 11.5)[ #hd([Conclusions], size: 44pt) {bullets(T.CONCLUSIONS, 24)}
  #v(0.1in) {fig("F4_calibration", 11.6 * k)} #cap[{md(T.CAPTIONS["calib"])}] ]
"""
    s += f"""
#place(top + left, dx: 1in, dy: 32.05in, line(length: 46in, stroke: 1.5pt + rule))
#at(1, 32.2, 16.5)[#hd([References], size: 28pt) {references(18, 2)}]
#at(18.2, 32.2, 9.6)[#hd([Community relevance], size: 28pt) #text(size: 20pt)[{md(T.COMMUNITY)}]]
#at(28.4, 32.2, 9.0)[#hd([Beyond CLL], size: 28pt) #text(size: 20pt)[{md(T.FUTURE)}]]
#at(38.0, 32.2, 9.0)[#hd([Acknowledgements], size: 28pt) {ack(18)}]
"""
    return s


# ====================================================================== Concept C
def concept_C(variant="strict", k=0.75):
    """Clinical narrative poster: four horizontal acts read top to bottom:
    the problem -> how it was tested -> what was found -> what it means."""
    s = preamble(25)
    act = lambda n, t: f'#text(font: "{SERIF}", size: 30pt, fill: teal)[{n}] #h(0.15in) #text(font: "{SERIF}", size: 30pt, fill: muted, style: "italic")[{t}]'
    s += f"""
#at(1, 0.7, 22)[
  #block(below: 0.5in)[#text(font: "{SERIF}", size: 104pt, fill: deep)[{md(T.TITLE)}]]
  #text(font: "{SERIF}", size: 36pt)[{md(T.SUBTITLE)}] \\
  #v(0.06in) #text(size: 27pt, weight: "bold")[{md(T.AUTHORS)}] \\
  #text(size: 25pt, fill: muted)[{md(T.AFFIL)}]
]
#at(24.5, 0.9, 22.5)[
  #text(font: "{SERIF}", size: 46pt, fill: deep, style: "italic")[Same diagnosis. Different futures.]
  #v(0.1in) #text(size: 27pt)[{md(T.HOOK)} {md(T.LOCAL)}]
]
#place(top + left, dx: 1in, dy: 4.95in, line(length: 46in, stroke: 1.2pt + rule))
#at(1, 5.1, 46)[ {act("I", "The question")} ]
#at(1, 5.85, 46)[ #block(inset: (left: 0.4in), stroke: (left: 4pt + teal))[#text(font: "{SERIF}", size: 40pt, fill: teal)[Research Question] \\ #text(font: "{SERIF}", size: 34pt, fill: deep)[{md(T.QUESTION)}]] ]
#place(top + left, dx: 1in, dy: 8.35in, line(length: 46in, stroke: 1.2pt + rule))
#at(1, 8.5, 46)[ {act("II", "How it was tested")} ]
#at(1, 9.25, 14.2)[ #hd([Abstract], size: 40pt) {abstract(24)} ]
#at(15.8, 9.25, 15.6)[ #hd([Methods], size: 40pt) {methods(24)} ]
#at(32.6, 9.45, 14.4)[ {fig("F1_design", 11.6)} #cap[{md(T.CAPTIONS["design"])}] ]
#place(top + left, dx: 1in, dy: 17.75in, line(length: 46in, stroke: 1.2pt + rule))
#at(1, 17.9, 46)[ {act("III", "What was found")} #h(0.4in) #text(font: "{SERIF}", size: 40pt, fill: deep)[Results] ]
#at(1, 18.7, {12.4 * k})[ {fig("F2_studyA_KM", 12.4 * k)} #text(size: 18pt)[#cap[{md(T.CAPTIONS["km_a"])}]] ]
#at({1 + 12.4 * k + 0.4}, 18.7, 6.6)[ #text(size: 25pt, weight: "bold", fill: deep)[Study A] \\ {bullets(T.RESULTS_A, 23)} ]
#at(22.0, 18.7, {12.4 * k})[ {fig("F3_studyB_cindex", 12.4 * k)} #cap[{md(T.CAPTIONS["cindex"])}] ]
#at({22 + 12.4 * k + 0.4}, 18.7, {47 - 22 - 12.4 * k - 0.4})[ #text(size: 25pt, weight: "bold", fill: deep)[Study B] \\ {bullets(T.RESULTS_B, 23)} ]
#place(top + left, dx: 1in, dy: 27.15in, line(length: 46in, stroke: 1.2pt + rule))
#at(1, 27.3, 46)[ {act("IV", "What it means")} #h(0.4in) #text(font: "{SERIF}", size: 40pt, fill: deep)[Conclusions] ]
#at(1, 28.05, 15)[ {bullets(T.CONCLUSIONS, 22)} ]
#at(16.5, 28.05, 8.5)[ {fig("F4_calibration", 8.4)} ]
#at(25.5, 28.05, 10.5)[ #text(size: 23pt, weight: "bold")[{md(T.COMMUNITY_HEAD)}] \\ #text(size: 20pt)[{md(T.COMMUNITY)}] #v(0.1in) #text(size: 23pt, weight: "bold")[{md(T.FUTURE_HEAD)}] \\ #text(size: 20pt)[{md(T.FUTURE)}] ]
#at(37.3, 28.05, 9.7)[ {fig("F5_framework", 9.6)} ]
#place(top + left, dx: 1in, dy: 32.7in, line(length: 46in, stroke: 1.2pt + rule))
#at(1, 32.85, 33)[ #text(size: 22pt, weight: "bold")[References] {references(17, 3)} ]
#at(35, 32.85, 12)[ #text(size: 22pt, weight: "bold")[Acknowledgements] \\ {ack(16)} ]
"""
    return s


if __name__ == "__main__":
    which = sys.argv[1:] or ["A"]
    for w in which:
        p = compile_concept(f"concept_{w}_strict", globals()[f"concept_{w}"]("strict"))
        print("wrote", p)
