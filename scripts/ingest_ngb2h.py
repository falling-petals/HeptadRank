"""Extract the synthetic four-heptad CCNG1 and CCmax NGB2H measurements."""

import csv
import gzip
import hashlib
import json
from math import isclose, log
from pathlib import Path
import re
from urllib.parse import quote
from urllib.error import URLError

from openpyxl import load_workbook

from release_inputs import fetch


REVISION = "5f7f89f2d00018f341b5a1b2c6f119c1f085eaf3"
REPO = "https://github.com/ajasja/NGB2H"
RAW = f"https://raw.githubusercontent.com/ajasja/NGB2H/{REVISION}/"
SOURCES = {
    "sequences": (
        "07_supplementary_files/tables/Table S2 Sequences of proteins used in libraries.xlsx",
        "ccdc0ff2944f7bfcc6b499eae005ebed12201373d31da510d95756ae78a61422",
        "raw_bytes",
    ),
    "interactions": (
        "07_supplementary_files/tables/Table S5 Interaction Scores from all libraries.xlsx",
        "c9f913e804b3823a4c28486e0acf40a36899c60ea05d018e069d3db092e3c45c",
        "raw_bytes",
    ),
    "ccng1_fasta": (
        "03_iCipa/data/all-8k.fasta",
        "23cf4d808abd4a30efcb5c4e2d07474178386dd2392467e37985f792f9c78064",
        "lf_normalized",
    ),
    "four_heptad_fasta": (
        "03_iCipa/full4heptad.fasta",
        "59dbafcf199f22ca5b9da3e118e4bbe09440b846c70b6b09d0326ce0deb8241c",
        "lf_normalized",
    ),
    "ccmax_barcodes": (
        "07_supplementary_files/uncertainty_estimation/data/sumR18k-unzip.csv.gz",
        "065c54fa125f426fedb7bb173912060412a825000b925f5154c28089f78c1e86",
        "raw_bytes",
    ),
    "ccng1_bcipa": (
        "05_ortoCC_DNA/analysis/model_data/190408_R8000_bcipa.scoring",
        "6a4c7c7094a94861f4ed13f1c2c100ad3e4cfaab7aeea218bdde96674757299b",
        "lf_normalized",
    ),
}
LIBRARIES = {
    "CCNG1": ("ccng1_pairs.csv", re.compile(r"4H\d+-b[AHN]"), 6731),
    "CCmax": ("ccmax_pairs.csv", re.compile(r"4H\d+-AA"), 12513),
}
FIELDS = (
    "protein_x", "protein_y", "sequence_x", "sequence_y", "interaction_score",
    "median_rna_dna", "background_x", "background_y", "barcode_count",
    "bcipa_score", "icipa_score", "source_row",
)
INTERFACE = tuple(pos for pos in range(29) if "fgabcde"[pos % 7] in "adeg")


def get_source(key: str, checkout: Path | None) -> bytes:
    path, expected_hash, hash_input = SOURCES[key]
    if checkout is None:
        try:
            data = fetch(RAW + quote(path))
        except (URLError, RuntimeError):
            fallback = f"https://api.github.com/repos/ajasja/NGB2H/contents/{quote(path)}?ref={REVISION}"
            data = fetch(fallback, accept="application/vnd.github.raw+json")
    else:
        data = (checkout / path).read_bytes()
    if hash_input == "lf_normalized":
        data = data.replace(b"\r\n", b"\n")
    if hashlib.sha256(data).hexdigest() != expected_hash:
        raise ValueError(f"Source SHA-256 mismatch: {path}")
    return data


def read_fasta(data: bytes) -> dict[str, str]:
    records = data.decode("ascii").split(">")[1:]
    return {
        lines[0].split()[0]: "".join(lines[1:])
        for record in records
        if (lines := record.splitlines())
    }


def read_sequences(source: bytes) -> dict[str, str]:
    from io import BytesIO

    workbook = load_workbook(BytesIO(source), read_only=True, data_only=True)
    try:
        return {
            name.removeprefix(">"): sequence.strip().upper()
            for name, sequence in workbook["Sequences"].iter_rows(min_row=2, values_only=True)
            if name and sequence and sequence.strip()
        }
    finally:
        workbook.close()


def interaction_sequence(
    name: str, library: str, sequences: dict[str, str], design: dict[str, str],
) -> str:
    base, _ = name.split("-")
    lookup = name if library == "CCNG1" else f"{base}-aA"
    sequence = sequences[lookup]
    author_design = design[name] if library == "CCNG1" else design[base]
    positions = range(29) if library == "CCNG1" else INTERFACE
    if len(sequence) != 29 or any(sequence[pos] != author_design[pos] for pos in positions):
        raise ValueError(f"Sequence or register mismatch for {library} {name}")
    return sequence


def run(checkout: Path | None, output: Path) -> None:
    from io import BytesIO

    sources = {key: get_source(key, checkout) for key in SOURCES}
    sequences = read_sequences(sources["sequences"])
    designs = {
        "CCNG1": read_fasta(sources["ccng1_fasta"]),
        "CCmax": read_fasta(sources["four_heptad_fasta"]),
    }
    barcodes = {
        (row["ID1"], row["ID2"]): (int(row["bcnum"]), float(row["medRDboth"]))
        for row in csv.DictReader(gzip.decompress(sources["ccmax_barcodes"]).decode().splitlines())
    }
    bcipa = {
        tuple(sorted((protein_x, protein_y))): float(score)
        for protein_x, protein_y, score in csv.reader(sources["ccng1_bcipa"].decode().splitlines())
    }
    workbook = load_workbook(BytesIO(sources["interactions"]), read_only=True, data_only=True)
    rows = {}
    try:
        for library, (_, pattern, expected_count) in LIBRARIES.items():
            selected = []
            for source_row, cells in enumerate(
                workbook[library].iter_rows(min_row=2, values_only=True), start=2,
            ):
                protein_x, protein_y, median, interaction = cells
                if not all(isinstance(name, str) and pattern.fullmatch(name)
                           for name in (protein_x, protein_y)):
                    continue
                if median == 0 and interaction == "#NUM!":
                    interaction = None
                elif not isclose(log(median), interaction, abs_tol=1e-12):
                    raise ValueError(f"Unexpected interaction score in {library} row {source_row}")
                sequence_x = interaction_sequence(protein_x, library, sequences, designs[library])
                sequence_y = interaction_sequence(protein_y, library, sequences, designs[library])
                bcnum, barcode_median = barcodes.get((protein_x, protein_y), (None, None))
                if barcode_median is not None and not isclose(median, barcode_median, abs_tol=1e-12):
                    raise ValueError(f"Barcode table median disagrees in {library} row {source_row}")
                bcipa_score = bcipa.get(tuple(sorted((protein_x, protein_y))))
                selected.append((
                    protein_x, protein_y, sequence_x, sequence_y, interaction, median,
                    protein_x.split("-")[1], protein_y.split("-")[1], bcnum,
                    bcipa_score, None, source_row,
                ))
            if len(selected) != expected_count:
                raise ValueError(f"Expected {expected_count} rows in {library}, found {len(selected)}")
            if len({row[:2] for row in selected}) != expected_count:
                raise ValueError(f"Found duplicated ordered pairs in {library}")
            rows[library] = selected
    finally:
        workbook.close()

    output.mkdir(parents=True, exist_ok=True)
    for library, (filename, _, _) in LIBRARIES.items():
        with (output / filename).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(FIELDS)
            writer.writerows(rows[library])
    metadata = {
        "article_doi": "10.1038/s41467-023-38697-x",
        "authors_deposit_doi": "10.5281/zenodo.7774717",
        "github": REPO,
        "github_revision": REVISION,
        "sources": {
            key: {"url": RAW + quote(path), "sha256": sha256, "sha256_input": hash_input}
            for key, (path, sha256, hash_input) in SOURCES.items()
        },
        "datasets": {
            filename: {
                "source_sheet": library,
                "rows": len(rows[library]),
                "sha256": hashlib.sha256((output / filename).read_bytes()).hexdigest(),
            }
            for library, (filename, _, _) in LIBRARIES.items()
        },
        "sequence_register": "29 residues in the register f(gabcdef)^4",
        "interaction_score": "Natural logarithm of the supplementary-table median RNA/DNA ratio.",
        "unscored_interactions": "Preserved S5 rows with a zero RNA/DNA ratio and omitted the undefined log score.",
        "orientation": "X and Y are the ordered assay assignments in Table S5.",
        "bcipa_score": "CCNG1 R8000 author benchmark score in the original Figure 3a convention.",
        "icipa_score": "The published iCipa was fitted to CCNG1. CCmax is a subsequent library.",
    }
    (output / "ngb2h_sources.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8", newline="\n",
    )
