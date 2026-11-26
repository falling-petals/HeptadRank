"""Rebuild the archived CCmax iCipa scores from the publisher's Figure 4e."""

import csv
from collections import defaultdict
from io import BytesIO, StringIO
from math import isclose, isfinite
from pathlib import Path
from zipfile import ZipFile

from openpyxl import load_workbook

from release_inputs import fetch, verify_bytes


SOURCE_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-38697-x"
    "/MediaObjects/41467_2023_38697_MOESM14_ESM.zip"
)
SOURCE_ZIP_SHA256 = "ff6af0d6e008add4ba352f363cae92e5a7a86561c61c09a53ed7912a974ce25a"
WORKBOOK_SHA256 = "ba3413f21bfa14dd6fcf4f522ab83cf3be2ecff7ae7e15f0ffc09f8721855863"
PAIRS_SHA256 = "b38009fa9aa7cecea9cfe896117ae583b6afa84d819724ef5c54793af8d49442"
OUTPUT_SHA256 = "120ee343598472e8614394b1efd89ac7417bbc2f9948791f9abf9e697ddd17d1"


def read_source(source_zip: Path | None, source_workbook: Path | None) -> bytes:
    if source_workbook is not None:
        workbook = source_workbook.read_bytes()
    else:
        if source_zip is None:
            archive = fetch(SOURCE_URL)
        else:
            archive = source_zip.read_bytes()
        verify_bytes(archive, SOURCE_ZIP_SHA256, "Publisher ZIP")
        with ZipFile(BytesIO(archive)) as bundle:
            workbook = bundle.read("Source_data.xlsx")
    verify_bytes(workbook, WORKBOOK_SHA256, "Publisher workbook")
    return workbook


def unordered_pair(protein_x: str, protein_y: str) -> tuple[str, str]:
    return (protein_x, protein_y) if protein_x <= protein_y else (protein_y, protein_x)


def extract_archive(workbook_data: bytes, primary_path: Path) -> bytes:
    primary = primary_path.read_bytes()
    verify_bytes(primary, PAIRS_SHA256, "CCmax pair table")
    ordered_rows = list(csv.DictReader(StringIO(primary.decode("utf-8"))))
    observations: dict[tuple[str, str], list[tuple[float, int]]] = defaultdict(list)
    for row in ordered_rows:
        pair = unordered_pair(row["protein_x"], row["protein_y"])
        observations[pair].append((float(row["median_rna_dna"]), int(row["barcode_count"])))

    workbook = load_workbook(BytesIO(workbook_data), read_only=True, data_only=True)
    scores: dict[tuple[str, str], float] = {}
    try:
        figure_rows = workbook["Figure 4e"].values
        if next(figure_rows) != ("X_peptide", "Y_peptide", "medavg", "icipa", "density"):
            raise ValueError("Unexpected Figure 4e columns")
        for protein_x, protein_y, median, score, _ in figure_rows:
            pair = unordered_pair(f"{protein_x}-AA", f"{protein_y}-AA")
            if pair in scores or pair not in observations or not isfinite(score):
                raise ValueError(f"Invalid or unmatched Figure 4e score for {pair}")
            measured = observations[pair]
            pooled = sum(value * count for value, count in measured) / sum(
                count for _, count in measured
            )
            if not isclose(median, pooled, rel_tol=1e-11, abs_tol=1e-13):
                raise ValueError(f"Figure 4e assay value disagrees with CCmax pair table for {pair}")
            scores[pair] = score
    finally:
        workbook.close()

    result = StringIO(newline="")
    writer = csv.writer(result, lineterminator="\n")
    writer.writerow(("protein_x", "protein_y", "icipa_score"))
    for row in ordered_rows:
        protein_x, protein_y = row["protein_x"], row["protein_y"]
        pair = unordered_pair(protein_x, protein_y)
        if pair in scores:
            writer.writerow((protein_x, protein_y, scores[pair]))
    output = result.getvalue().encode("utf-8")
    verify_bytes(output, OUTPUT_SHA256, "Archived iCipa CSV")
    return output
