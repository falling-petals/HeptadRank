# HeptadRank table replay

Run from this directory with Python 3.10 or later. The verifier uses the standard library and runs offline.

```sh
python verify_tables.py
```

The verifier recomputes Tables 1–8 from `per_target.csv` and checks every header and cell, including bold formatting, against `expected_tables.md`. A mismatch exits with a nonzero status. Use `python -X utf8 verify_tables.py --emit` to print the recomputed Markdown tables.

`per_target.csv` contains the frozen per-target metrics used in those tables. Target identifiers are scoped to each cohort, and paired pick-set identifiers are scoped to each cohort and target. Both use HMAC-SHA-256 with a key discarded after export. The paired comparisons use the pick identifiers to test whether the selected set changed.
