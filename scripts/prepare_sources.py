"""Rebuild the frozen CCNG1 and CCmax inputs from their public releases."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from extract_figure4e import extract_archive, read_source
from ingest_ngb2h import run as ingest_ngb2h
from published_scores import score_measured_library
from release_inputs import ASSET_SHA256, INPUT_SHA256, fetch, verify_bytes


ASSAY_LIBRARIES = ("ccng1", "ccmax")
SCORER_URL = "https://ljubetic-lab.si/icipa/"


def prepare_sources(destination: Path) -> None:
    if all((destination / name).is_file() and sha256((destination / name).read_bytes()).hexdigest() == digest
           for name, digest in INPUT_SHA256.items()):
        print("Using SHA-256 verified assay inputs.", flush=True)
        return

    print("Reconstructing the assay inputs from pinned public sources.", flush=True)
    with TemporaryDirectory(prefix=".heptadrank-source-", dir=destination.parent) as temporary:
        stage = Path(temporary)
        ingest_ngb2h(None, stage)
        workbook = read_source(None, None)
        archive = extract_archive(workbook, stage / "ccmax_pairs.csv")
        (stage / "ccmax_archived_icipa.csv").write_bytes(archive)

        for name, digest in ASSET_SHA256.items():
            source = fetch(SCORER_URL + name)
            verify_bytes(source, digest, SCORER_URL + name)
            (stage / name).write_bytes(source)

        for library in ASSAY_LIBRARIES:
            score_measured_library(stage, library)
        for name, digest in INPUT_SHA256.items():
            verify_bytes((stage / name).read_bytes(), digest, name)

        destination.mkdir(exist_ok=True)
        for name in (*INPUT_SHA256, "ngb2h_sources.json"):
            (stage / name).replace(destination / name)
