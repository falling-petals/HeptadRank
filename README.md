# HeptadRank

Reproducibility code for *HeptadRank for first-choice partner selection in synthetic coiled-coil libraries*. The benchmark evaluates the first recommendation from fixed candidate pools of previously measured synthetic four-heptad tags. HeptadRank adds a position-specific residual to the calibrated web iCipa score.

## Rebuild the benchmark

Use Python 3.14 and a CPU. The first run needs internet access to download the fixed public sources listed below.

```sh
python -m pip install -r requirements.txt
python scripts/replay_ccmax_public.py
```

The script checks source hashes, rebuilds the assay tables and published scores, fits on the 6,221 CCNG1 pairs, then evaluates 4,348 matched CCmax pairs across 284 targets. Results are written to `outputs/`. Use `--output` with a new folder to rerun. Subsequent runs can reuse the SHA-256-verified inputs in `data/`.

| Output | Content |
| --- | --- |
| `outputs/matched/summary.csv` | Table 1 for the two readouts of the matched CCmax benchmark |
| `outputs/selection_loss/` | Per-target plot values and summary for Figure 3 |
| `outputs/position_control/` | Shared-position comparison and coefficient diagnostics for Figure S1 |
| `outputs/audit.json` | Input hashes, dependencies, result checks and output hashes |

On the primary Figure 4e readout, the top-decile hit rate is 84.27% for archived iCipa, 85.21% for web iCipa, and 88.03% for HeptadRank. The Table S5 readout summarizes the same measured pairs. The compact reference files in `expected/` are used to check the results after fitting and evaluation.

## Verify the eight tables offline

```sh
python table_replay/verify_tables.py
```

See [table_replay](table_replay/README.md) for the derived, anonymized target-level records. This path verifies the reported tables using frozen outcomes. The public-source replay above independently reconstructs the main benchmark and the two diagnostics.

## Public sources

- Boldridge et al., *Nature Communications* (2023). [Paper and source data](https://doi.org/10.1038/s41467-023-38697-x).
- NGB2H assay source files from a [pinned GitHub revision](https://github.com/ajasja/NGB2H/tree/5f7f89f2d00018f341b5a1b2c6f119c1f085eaf3), with a separate [archived release](https://doi.org/10.5281/zenodo.7774717).
- The [published iCipa web scorer](https://ljubetic-lab.si/icipa/). Its version is fixed by the published asset checksums in `scripts/release_inputs.py`.

The repository's original code is under the [MIT License](LICENSE). Upstream measurements and the published scorer are obtained directly from their original hosts under their own terms.
