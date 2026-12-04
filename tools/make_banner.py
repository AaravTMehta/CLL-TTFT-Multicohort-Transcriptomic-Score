"""Generate docs/assets/banner.svg — an original, animated ILLUSTRATION of a CLL peripheral-blood smear
(Wright-Giemsa palette): small mature lymphocytes with clumped "soccer-ball" chromatin, smudge cells,
red cells with central pallor and platelets, drifting slowly as if under a microscope.
Not patient data and not traced from any image. Deterministic (fixed seed): python tools/make_banner.py
"""
import math
import random
from pathlib import Path

W, H = 1280, 360
UM = 2.9                     # pixels per micrometre (red cell ~7.5 um -> r ~ 11 px ... drawn slightly larger)
rng = random.Random(20261204)
OUT = Path(__file__).resolve().parents[1] / "docs" / "assets" / "banner.svg"


def poisson(n, rmin, existing, pad=4, xr=(-80, W + 80), yr=(-40, H + 40)):
    pts, tries = [], 0
    while len(pts) < n and tries < 20000:
        tries += 1
        x, y = rng.uniform(*xr), rng.uniform(*yr)
        if all(math.hypot(x - a, y - b) > rmin + r + pad for a, b, r in existing + pts):
            pts.append((x, y, rmin))
    return pts


cll = poisson(42, 30, [])
smudge = poisson(6, 26, cll)
rbc = poisson(120, 21, cll + smudge, pad=1)
plt = poisson(70, 3, cll + smudge + rbc, pad=2)


def blob(cx, cy, r, k=9, jitter=0.18):
    """Smooth irregular closed path (for smudge cells)."""
    pts = [(cx + r * (1 + rng.uniform(-jitter, jitter)) * math.cos(2 * math.pi * i / k),
            cy + r * (1 + rng.uniform(-jitter, jitter)) * 0.8 * math.sin(2 * math.pi * i / k)) for i in range(k)]
    d = f"M{(pts[0][0] + pts[-1][0]) / 2:.1f},{(pts[0][1] + pts[-1][1]) / 2:.1f} "
    for i in range(k):
        p, q = pts[i], pts[(i + 1) % k]
        d += f"Q{p[0]:.1f},{p[1]:.1f} {(p[0] + q[0]) / 2:.1f},{(p[1] + q[1]) / 2:.1f} "
    return d + "Z"


parts = []
add = parts.append
add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img" '
    f'aria-label="Animated illustration of a chronic lymphocytic leukemia blood smear">')
add("""<style>
  .drift1 { animation: d1 38s ease-in-out infinite alternate; }
  .drift2 { animation: d2 52s ease-in-out infinite alternate; }
  .drift3 { animation: d3 30s ease-in-out infinite alternate; }
  .breathe { animation: br 9s ease-in-out infinite alternate; transform-origin: 640px 180px; }
  .scan { animation: sc 7s linear infinite; }
  @keyframes d1 { from { transform: translate(0px, 0px); } to { transform: translate(-46px, 9px); } }
  @keyframes d2 { from { transform: translate(0px, 0px); } to { transform: translate(-28px, -7px); } }
  @keyframes d3 { from { transform: translate(0px, 0px); } to { transform: translate(-64px, 4px); } }
  @keyframes br { from { filter: blur(0px); } to { filter: blur(0.6px); } }
  @keyframes sc { from { transform: translateX(-200px); } to { transform: translateX(1480px); } }
  @media (prefers-reduced-motion: reduce) { .drift1, .drift2, .drift3, .breathe, .scan { animation: none; } }
</style>""")
add("<defs>")
add("""<radialGradient id="bg" cx="50%" cy="50%" r="75%"><stop offset="0" stop-color="#fbf1f4"/><stop offset="0.7" stop-color="#f1dde6"/><stop offset="1" stop-color="#d9bfcd"/></radialGradient>
<radialGradient id="rbc" cx="50%" cy="50%" r="50%"><stop offset="0" stop-color="#f7e3e8"/><stop offset="0.45" stop-color="#f2c9d3"/><stop offset="0.85" stop-color="#e49fb2"/><stop offset="1" stop-color="#d68aa0"/></radialGradient>
<radialGradient id="cyto" cx="50%" cy="50%" r="50%"><stop offset="0.75" stop-color="#bcc8ee"/><stop offset="1" stop-color="#9fb0e3"/></radialGradient>
<radialGradient id="nuc" cx="42%" cy="38%" r="65%"><stop offset="0" stop-color="#7a52b3"/><stop offset="1" stop-color="#4b2a85"/></radialGradient>
<radialGradient id="smudge" cx="50%" cy="50%" r="50%"><stop offset="0" stop-color="#7f5bb8" stop-opacity="0.75"/><stop offset="1" stop-color="#b79bd9" stop-opacity="0.2"/></radialGradient>
<linearGradient id="fade" x1="0" x2="1"><stop offset="0" stop-color="#140c22" stop-opacity="0.92"/><stop offset="0.38" stop-color="#140c22" stop-opacity="0.72"/><stop offset="0.62" stop-color="#140c22" stop-opacity="0"/></linearGradient>
<radialGradient id="vig" cx="50%" cy="50%" r="72%"><stop offset="0.6" stop-color="#000" stop-opacity="0"/><stop offset="1" stop-color="#000" stop-opacity="0.45"/></radialGradient>
<linearGradient id="scan" x1="0" x2="1"><stop offset="0" stop-color="#fff" stop-opacity="0"/><stop offset="0.5" stop-color="#fff" stop-opacity="0.16"/><stop offset="1" stop-color="#fff" stop-opacity="0"/></linearGradient>""")
for s in range(4):   # chromatin clumping textures (dark blotches clipped to the nucleus)
    add(f'<filter id="chr{s}" x="0" y="0" width="100%" height="100%"><feTurbulence type="fractalNoise" baseFrequency="0.16" '
        f'numOctaves="2" seed="{7 + 13 * s}" result="n"/><feColorMatrix in="n" type="matrix" values="0 0 0 0 0.16  0 0 0 0 0.07  '
        f'0 0 0 0 0.30  0 0 0 -7 3.6" result="m"/><feComposite in="m" in2="SourceGraphic" operator="in"/></filter>')
add("</defs>")
add(f'<rect width="{W}" height="{H}" fill="url(#bg)"/>')
add('<g class="breathe">')

# red cells (back layer)
add('<g class="drift2">')
for x, y, r in rbc:
    rr = r * rng.uniform(0.92, 1.08); rx = rr * rng.uniform(0.94, 1.0)
    add(f'<ellipse cx="{x:.1f}" cy="{y:.1f}" rx="{rx:.1f}" ry="{rr:.1f}" fill="url(#rbc)" '
        f'transform="rotate({rng.uniform(0, 180):.0f} {x:.1f} {y:.1f})" opacity="{rng.uniform(0.82, 0.97):.2f}"/>')
add('</g>')

# platelets + smudge cells (middle layer)
add('<g class="drift3">')
for x, y, _ in plt:
    k = rng.randint(1, 3)
    for _ in range(k):
        add(f'<circle cx="{x + rng.uniform(-4, 4):.1f}" cy="{y + rng.uniform(-4, 4):.1f}" r="{rng.uniform(1.4, 2.6):.1f}" fill="#8a5fbf" opacity="0.85"/>')
for x, y, r in smudge:
    add(f'<path d="{blob(x, y, r * rng.uniform(1.0, 1.35))}" fill="url(#smudge)" transform="rotate({rng.uniform(0, 180):.0f} {x:.1f} {y:.1f})"/>')
    for _ in range(5):
        add(f'<path d="{blob(x + rng.uniform(-8, 8), y + rng.uniform(-6, 6), r * 0.35)}" fill="#6c45a8" opacity="0.28"/>')
add('</g>')

# CLL cells (front layer): thin cytoplasm rim, round nucleus with clumped chromatin
add('<g class="drift1">')
for i, (x, y, r) in enumerate(cll):
    rr = r * rng.uniform(0.88, 1.08); nr = rr * rng.uniform(0.82, 0.88)
    ox, oy = rng.uniform(-2.5, 2.5), rng.uniform(-2.5, 2.5)
    add(f'<g transform="rotate({rng.uniform(0, 360):.0f} {x:.1f} {y:.1f})">')
    add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{rr:.1f}" fill="url(#cyto)" opacity="0.95"/>')
    add(f'<circle cx="{x + ox:.1f}" cy="{y + oy:.1f}" r="{nr:.1f}" fill="url(#nuc)"/>')
    add(f'<circle cx="{x + ox:.1f}" cy="{y + oy:.1f}" r="{nr:.1f}" fill="#2a1450" filter="url(#chr{i % 4})"/>')
    add(f'<circle cx="{x + ox - nr * 0.3:.1f}" cy="{y + oy - nr * 0.35:.1f}" r="{nr * 0.28:.1f}" fill="#ffffff" opacity="0.08"/>')
    add('</g>')
add('</g>')
add('</g>')

# optics: vignette, scan glint, title panel, scale bar
add(f'<rect width="{W}" height="{H}" fill="url(#vig)"/>')
add(f'<rect class="scan" x="0" y="0" width="160" height="{H}" fill="url(#scan)"/>')
add(f'<rect width="{W}" height="{H}" fill="url(#fade)"/>')
font = "font-family=\"-apple-system,BlinkMacSystemFont,'Segoe UI',Helvetica,Arial,sans-serif\""
add(f'<text x="56" y="132" {font} font-size="64" font-weight="700" fill="#ffffff" letter-spacing="1">CLL-TTFT</text>')
add(f'<text x="58" y="176" {font} font-size="22" fill="#e9dcf7">Transcriptomic prediction of time to first treatment</text>')
add(f'<text x="58" y="204" {font} font-size="22" fill="#e9dcf7">in chronic lymphocytic leukemia</text>')
add(f'<text x="58" y="252" {font} font-size="15" fill="#bfa9de">4 cohorts · 535 patients · microarray + RNA-seq · nested leave-one-cohort-out</text>')
bar = 10 * UM * 2.5   # drawing is magnified ~2.5x relative to UM
add(f'<rect x="{W - 330}" y="{H - 62}" width="322" height="56" rx="8" fill="#ffffff" opacity="0.72"/>')
add(f'<rect x="{W - 56 - bar:.1f}" y="{H - 34}" width="{bar:.1f}" height="4" fill="#1d1230" opacity="0.85"/>')
add(f'<text x="{W - 56 - bar / 2:.1f}" y="{H - 42}" {font} font-size="12" text-anchor="middle" fill="#1d1230" opacity="0.85">10 µm</text>')
add(f'<text x="{W - 16}" y="{H - 12}" {font} font-size="10" text-anchor="end" fill="#1d1230" opacity="0.55">Illustration · Wright-Giemsa style · not patient data</text>')
add("</svg>")
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(parts) + "\n")
print(f"wrote {OUT} ({OUT.stat().st_size / 1024:.0f} KB)")
