"""Generate docs/assets/logo.svg — project logo: a CLL lymphocyte (clumped chromatin) with a falling
time-to-treatment curve, and the CLL-TTFT wordmark. Original drawing; deterministic: python tools/make_logo.py
"""
import math
import random
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "docs" / "assets" / "logo.svg"
rng = random.Random(7)
FONT = "font-family=\"-apple-system,BlinkMacSystemFont,'Segoe UI',Helvetica,Arial,sans-serif\""
W, H, CX, CY = 360, 132, 70, 66

s = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img" aria-label="CLL-TTFT logo">',
     "<defs>",
     '<radialGradient id="cy" cx="45%" cy="40%" r="60%"><stop offset="0.7" stop-color="#cdd6f6"/><stop offset="1" stop-color="#9fb0e3"/></radialGradient>',
     '<radialGradient id="nu" cx="40%" cy="35%" r="70%"><stop offset="0" stop-color="#8a62c4"/><stop offset="1" stop-color="#4b2a85"/></radialGradient>',
     '<linearGradient id="wm" x1="0" x2="1"><stop offset="0" stop-color="#5b2a9e"/><stop offset="1" stop-color="#1f6fd1"/></linearGradient>',
     "</defs>",
     f'<rect width="{W}" height="{H}" rx="16" fill="#ffffff"/>',
     f'<circle cx="{CX}" cy="{CY}" r="50" fill="url(#cy)"/>',
     f'<circle cx="{CX + 2}" cy="{CY + 1}" r="41" fill="url(#nu)"/>']
for _ in range(16):     # chromatin clumps ("soccer-ball" pattern)
    a, r = rng.uniform(0, 2 * math.pi), 34 * math.sqrt(rng.uniform(0, 1))
    s.append(f'<circle cx="{CX + 2 + r * math.cos(a):.1f}" cy="{CY + 1 + r * math.sin(a):.1f}" r="{rng.uniform(3.5, 7):.1f}" fill="#2a1450" opacity="0.55"/>')
s.append(f'<circle cx="{CX - 12}" cy="{CY - 15}" r="10" fill="#ffffff" opacity="0.14"/>')
# falling Kaplan-Meier-style step curve across the cell
pts = [(18, 30), (40, 30), (40, 44), (62, 44), (62, 62), (84, 62), (84, 84), (104, 84), (104, 98), (124, 98)]
s.append(f'<path d="M' + " L".join(f"{x},{y}" for x, y in pts) + '" fill="none" stroke="#ffffff" stroke-width="8" stroke-linejoin="round" stroke-linecap="round" opacity="0.9"/>')
s.append(f'<path d="M' + " L".join(f"{x},{y}" for x, y in pts) + '" fill="none" stroke="#f47230" stroke-width="4.5" stroke-linejoin="round" stroke-linecap="round"/>')
s.append(f'<text x="138" y="76" {FONT} font-size="44" font-weight="800" fill="url(#wm)" letter-spacing="0.5">CLL-TTFT</text>')
s.append(f'<text x="140" y="100" {FONT} font-size="13" fill="#5f5873">time to first treatment in CLL</text>')
s.append("</svg>")
OUT.write_text("\n".join(s) + "\n")
print("written", OUT)
