"""Export all poster text (single source: content/content.py) as Markdown and editable Word."""
import re
import subprocess
from pathlib import Path

from typeset import T, word_counts, PH8

OUT = PH8 / "content"


def plain(s):
    s = re.sub(r"\^\{(.+?)\}", r"^\1^", s)          # pandoc superscript
    return s.replace("[[", "**[PLACEHOLDER: ").replace("]]", "]**")


wc = word_counts()
L = [f"# {T.TITLE}", f"## {T.SUBTITLE}", "", f"**{T.AUTHORS}**  ", plain(T.AFFIL), "",
     "_Draft poster text for student and advisor review. Edit content/content.py (single source) and rebuild; "
     "every number is audited against the Phase 4 freeze by quality_control/audit.py._", "",
     "## Clinical problem (header)", plain(T.HOOK), "", f"## Research Question ({wc['research_question']} words)",
     plain(T.QUESTION), "", f"Local context: {plain(T.LOCAL)}", "",
     f"## Abstract ({wc['abstract']} words)"]
L += [f"**{h}** {plain(b)}\n" for h, b in T.ABSTRACT]
L += [f"## Methods ({wc['methods']} words)"]
L += [f"**{h}.** {plain(b)}\n" for h, b in T.METHODS]
L += [f"## Results ({wc['results']} words)", f"### {T.RESULTS_A_HEAD}"] + [plain(x) + "\n" for x in T.RESULTS_A]
L += [f"### {T.RESULTS_B_HEAD}"] + [plain(x) + "\n" for x in T.RESULTS_B]
L += [f"### Reading the statistics ({wc['glossary']} words)"] + [f"- **{k}:** {plain(v)}" for k, v in T.GLOSSARY]
L += ["", f"## Conclusions (conclusions + community + future: {wc['conclusions_total']} words)"]
L += [plain(x) + "\n" for x in T.CONCLUSIONS]
L += [f"### {T.COMMUNITY_HEAD}", plain(T.COMMUNITY), "", f"### {T.FUTURE_HEAD}", plain(T.FUTURE), "",
      "_Calibration consequence (used in the Figure 4 caption):_ " + plain(T.CALIB_NOTE), "",
      "## Figure captions"]
L += [f"- **{k}** ({wc['captions'][k]} words): {plain(v)}" for k, v in T.CAPTIONS.items()]
L += ["", f"## References ({wc['references']} words)"] + [f"- {plain(r)}" for r in T.REFERENCES]
L += ["", f"## Acknowledgements ({wc['acknowledgements']} words)", plain(T.ACK), "",
      "## Word counts", "| Section | Words | HOSA suggested limit |", "|---|---|---|",
      f"| Title block | {wc['title_block']} | 100 max |", f"| Abstract | {wc['abstract']} | ~250 |",
      f"| Methods | {wc['methods']} | ~200 |", f"| Results (text) | {wc['results']} | ~200 |",
      f"| Conclusions (incl. community, future) | {wc['conclusions_total']} | ~200 |",
      f"| References | {wc['references']} | ~100 (slightly over; six essential sources) |"]
md_path = OUT / "poster_text.md"
md_path.write_text("\n".join(L) + "\n")
subprocess.run(["pandoc", str(md_path), "-o", str(OUT / "poster_text.docx")], check=True)
print("wrote", md_path, "and poster_text.docx")
