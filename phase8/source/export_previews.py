"""Render previews, section crops, concept sheet and the print-scale test page."""
import subprocess
from pathlib import Path
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
PH8 = Path(__file__).resolve().parents[1]
F, P, CP = PH8 / "final", PH8 / "final/previews", PH8 / "concepts/previews"
P.mkdir(parents=True, exist_ok=True); CP.mkdir(parents=True, exist_ok=True)
run = lambda *a: subprocess.run(a, check=True)
for v in ("strict", "composite"):
    run("pdftoppm", "-r", "100", "-png", "-singlefile", str(F / f"poster_{v}.pdf"), str(P / f"poster_{v}_preview_100dpi"))
for c in "ABC":
    run("pdftoppm", "-r", "40", "-png", "-singlefile", str(PH8 / f"concepts/concept_{c}_strict.pdf"), str(CP / f"concept_{c}_preview"))
ims = [Image.open(CP / f"concept_{c}_preview.png") for c in "ABC"]
w, h = ims[0].size
sheet = Image.new("RGB", (w * 3 + 40, h), "white")
for i, im in enumerate(ims):
    sheet.paste(im, (i * (w + 20), 0))
sheet.save(CP / "concepts_side_by_side.png")
d = 200
run("pdftoppm", "-r", str(d), "-png", "-singlefile", str(F / "poster_strict.pdf"), "/tmp/p200")
im = Image.open("/tmp/p200.png")
def crop(name, x0, y0, x1, y1, s=0.5):
    c = im.crop((int(x0 * d), int(y0 * d), int(x1 * d), int(y1 * d)))
    c.resize((int(c.size[0] * s), int(c.size[1] * s))).save(P / f"section_{name}.png")
crop("1_header", 0, 0, 48, 6.6); crop("2_left_abstract_methods", 0.5, 6.4, 13.5, 32.2)
crop("3_center_results", 13.5, 6.4, 34.5, 32.2); crop("4_right_conclusions", 34.5, 6.4, 47.5, 32.2)
crop("5_footer", 0.5, 31.9, 47.5, 36)
c = im.crop((int(13.8 * d), int(8.6 * d), int(24.3 * d), int(16.6 * d)))
page = Image.new("RGB", (int(11 * d), int(8.5 * d)), "white"); page.paste(c, (int(0.25 * d), int(0.25 * d)))
page.save(F / "print_scale_test_letter_100pct.pdf", resolution=d)
print("previews written")
