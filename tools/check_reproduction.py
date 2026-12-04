"""Compare the regenerated outputs with the committed versions (git HEAD).

Text and data files (JSON, CSV, NPY, logs) must be byte-identical. PNG figures must be pixel-identical:
their compressed bytes can differ between Pillow/zlib builds even when the image is the same.
Exit code 0 = reproduced."""
import io
import subprocess
import sys
import numpy as np
from PIL import Image

FOLDERS = ["results", "models", "docs/figures"]
changed = subprocess.run(["git", "diff", "--name-only", "--", *FOLDERS], capture_output=True, text=True).stdout.split()
untracked = subprocess.run(["git", "ls-files", "--others", "--exclude-standard", "--", *FOLDERS], capture_output=True, text=True).stdout.split()
failures = []
for f in changed:
    if f.endswith(".png"):
        old = Image.open(io.BytesIO(subprocess.run(["git", "show", f"HEAD:{f}"], capture_output=True).stdout)).convert("RGBA")
        new = Image.open(f).convert("RGBA")
        if old.size != new.size or not np.array_equal(np.asarray(old), np.asarray(new)):
            failures.append(f"{f}: image content differs")
    else:
        failures.append(f"{f}: content differs")
for f in untracked:
    failures.append(f"{f}: new file not in the repository")
n_png = sum(f.endswith(".png") for f in changed)
if failures:
    print("NOT reproduced:\n  " + "\n  ".join(failures)); sys.exit(1)
print(f"Reproduced: all outputs in {', '.join(FOLDERS)} match the committed versions "
      f"({n_png} PNG(s) re-encoded with identical pixels).")
