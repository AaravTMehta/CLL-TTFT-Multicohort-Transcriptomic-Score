"""Step 00 — Verify every input file against config/data_manifest.tsv (SHA-256).
Stops the pipeline if a required file is missing or altered."""
import sys
from cllttft.inputs import verify

v = verify()
print(v.to_string(index=False))
bad = v[(v.required == "yes") & (v.status != "OK")]
if len(bad):
    sys.exit(f"\n{len(bad)} required input(s) missing or altered — see data/README.md")
print("\nAll required inputs present and verified.")
