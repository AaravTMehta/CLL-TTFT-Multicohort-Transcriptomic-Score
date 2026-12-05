# Model 2 development logs (Dec 2, 2026; archival)

Console logs of the two registered Model 2 development runs (OSF Addendum 1, vepmd). Kept as a record; not produced by
`make all`. Run 1 had the elastic-net bug described in `models/model2_locked/README.md`; run 2 is the run that was
locked. Step 02 (`pipeline/02_develop_model2.py`) regenerates the selection table, folds and locked weights and asserts
they equal the stored lock.
