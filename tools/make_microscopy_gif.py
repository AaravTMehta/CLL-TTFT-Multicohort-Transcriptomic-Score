from pathlib import Path
from PIL import Image, ImageOps
import math

root = Path(__file__).resolve().parents[1]
source = Image.open(root / "docs/assets/photos/cll_smear_uthman.jpg").convert("RGB")
w, h = 760, 280
frames = []
for i in range(72):
    phase = (1 - math.cos(2 * math.pi * i / 72)) / 2
    zoom = 1.04 + 0.13 * phase
    frame = ImageOps.fit(source, (round(w * zoom), round(h * zoom)), method=Image.Resampling.LANCZOS)
    x = round((frame.width - w) * (0.35 + 0.3 * phase))
    y = (frame.height - h) // 2
    frame = frame.crop((x, y, x+w, y+h))
    shade = Image.new("RGBA", (w,h))
    shade.putdata([(25,12,42,round(65 * (abs(2*x/w-1)**3))) for y in range(h) for x in range(w)])
    frame = Image.alpha_composite(frame.convert("RGBA"), shade).convert("RGB")
    frames.append(frame.quantize(colors=128))
frames[0].save(root / "docs/assets/cll-microscopy.gif", save_all=True, append_images=frames[1:], duration=100, loop=0, optimize=True)
