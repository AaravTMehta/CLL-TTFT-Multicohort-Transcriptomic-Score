"""Generate docs/assets/banner.svg: animated README banner made from two real CLL peripheral-blood smear photos.
Each photo drifts and zooms slowly (like moving a microscope slide) and the two cross-fade, with the project title on top.

Photos (Wikimedia Commons; see docs/assets/photos/ATTRIBUTION.md):
  cll_smear_thompson.jpg  Mary Ann Thompson, CC BY-SA 3.0
  cll_smear_uthman.jpg    Ed Uthman, CC BY-SA 2.0
Changes made: resized, re-encoded, Thompson photo mirrored left-right, cropped by the banner frame, animated, title and credit overlaid.
The banner is an adaptation, so it is licensed CC BY-SA 3.0 (not under the repository's MIT license).
Deterministic: python tools/make_photo_banner.py
"""
import base64
import io
from pathlib import Path
from PIL import Image, ImageOps

ROOT = Path(__file__).resolve().parents[1]
PH, OUT = ROOT / "docs" / "assets" / "photos", ROOT / "docs" / "assets" / "banner.svg"
W, H, CYC, IMW = 1280, 360, 26, 1300
FONT = "font-family=\"-apple-system,BlinkMacSystemFont,'Segoe UI',Helvetica,Arial,sans-serif\""


def embed(name, mirror=False):
    im = Image.open(PH / name).convert("RGB")
    if mirror:
        im = ImageOps.mirror(im)   # puts the cell cluster on the right, clear of the title
    im = im.resize((IMW, round(im.height * IMW / im.width)), Image.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, "JPEG", quality=80, optimize=True, progressive=False)   # no EXIF/timestamps -> deterministic
    return base64.b64encode(buf.getvalue()).decode(), im.height


a64, ah = embed("cll_smear_thompson.jpg", mirror=True)
b64, bh = embed("cll_smear_uthman.jpg")
s = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
     'role="img" aria-label="Real peripheral-blood smear photos from chronic lymphocytic leukemia, slowly moving as under a microscope">',
     "<style>",
     f".la {{ animation: ma {CYC}s ease-in-out infinite; }} .lb {{ animation: mb {CYC}s ease-in-out infinite; }}",
     f".fa {{ animation: fa {CYC}s linear infinite; }} .sc {{ animation: sc 8s linear infinite; }}",
     # photo A: visible 0-50 %, drifts up-left and zooms in; photo B: visible 50-100 %
     "@keyframes ma { 0% { transform: translate(-10px, -230px) scale(1); } 50% { transform: translate(-70px, -300px) scale(1.06); } "
     "100% { transform: translate(-10px, -230px) scale(1); } }",
     "@keyframes mb { 0% { transform: translate(-80px, -260px) scale(1.06); } 50% { transform: translate(0px, -170px) scale(1); } "
     "100% { transform: translate(-80px, -260px) scale(1.06); } }",
     "@keyframes fa { 0% { opacity: 1; } 44% { opacity: 1; } 52% { opacity: 0; } 94% { opacity: 0; } 100% { opacity: 1; } }",
     f"@keyframes sc {{ from {{ transform: translateX(-220px); }} to {{ transform: translateX({W + 220}px); }} }}",
     "@media (prefers-reduced-motion: reduce) { .la, .lb, .fa, .sc { animation: none; } }",
     "</style>",
     "<defs>",
     '<linearGradient id="fade" x1="0" x2="1"><stop offset="0" stop-color="#140c22" stop-opacity="0.93"/>'
     '<stop offset="0.36" stop-color="#140c22" stop-opacity="0.74"/><stop offset="0.6" stop-color="#140c22" stop-opacity="0"/></linearGradient>',
     '<radialGradient id="vig" cx="50%" cy="50%" r="72%"><stop offset="0.6" stop-color="#000" stop-opacity="0"/><stop offset="1" stop-color="#000" stop-opacity="0.4"/></radialGradient>',
     '<linearGradient id="scan" x1="0" x2="1"><stop offset="0" stop-color="#fff" stop-opacity="0"/><stop offset="0.5" stop-color="#fff" stop-opacity="0.13"/><stop offset="1" stop-color="#fff" stop-opacity="0"/></linearGradient>',
     f'<clipPath id="frame"><rect width="{W}" height="{H}"/></clipPath>',
     "</defs>",
     '<g clip-path="url(#frame)">',
     f'<g class="lb"><image width="{IMW}" height="{bh}" xlink:href="data:image/jpeg;base64,{b64}" href="data:image/jpeg;base64,{b64}"/></g>',
     f'<g class="fa"><g class="la"><image width="{IMW}" height="{ah}" xlink:href="data:image/jpeg;base64,{a64}" href="data:image/jpeg;base64,{a64}"/></g></g>',
     f'<rect width="{W}" height="{H}" fill="url(#vig)"/>',
     f'<rect class="sc" width="180" height="{H}" fill="url(#scan)"/>',
     f'<rect width="{W}" height="{H}" fill="url(#fade)"/>',
     f'<text x="56" y="132" {FONT} font-size="64" font-weight="700" fill="#ffffff" letter-spacing="1">CLL-TTFT</text>',
     f'<text x="58" y="176" {FONT} font-size="22" fill="#e9dcf7">A multicohort transcriptomic score for time to first treatment</text>',
     f'<text x="58" y="204" {FONT} font-size="22" fill="#e9dcf7">in CLL, independent of IGHV and genomic risk</text>',
     f'<text x="58" y="252" {FONT} font-size="15" fill="#cdbbe8">4 cohorts · 535 patients · microarray + RNA-seq · leave-one-cohort-out validation</text>',
     f'<rect x="{W - 482}" y="{H - 30}" width="470" height="20" rx="4" fill="#140c22" fill-opacity="0.55"/>',
     f'<text x="{W - 20}" y="{H - 16}" text-anchor="end" {FONT} font-size="11" fill="#ffffff">'
     'Real CLL blood smears: M. A. Thompson (CC BY-SA 3.0), E. Uthman (CC BY-SA 2.0)</text>',
     "</g>",
     "</svg>"]
OUT.write_text("\n".join(s) + "\n")
print("written", OUT, f"{OUT.stat().st_size / 1024:.0f} KB")
