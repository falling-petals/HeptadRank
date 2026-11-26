"""Score NGB2H synthetic four-heptad pairs with the authors' published WebAssembly."""

import csv
import math
import struct
from pathlib import Path

from release_inputs import ASSET_SHA256, INPUT_SHA256, verify_bytes


SEQUENCE_COLUMNS = ("sequence_x", "sequence_y")
SCORE_COLUMNS = (
    "icipa_score", "bcipa_score", "potapov_score", "icipa_alignment", "icipa_orientation"
)
ENGINES = ("icipa_nter_core", "bcipa", "potapov")
ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")
CORE_POSITIONS = (2, 9, 16, 23)
BUFFER_SIZE = 1024
RESULT = struct.Struct("<fiB")


class PublishedScorer:
    def __init__(self, asset_dir: Path) -> None:
        try:
            import wasmtime
        except ImportError as exc:
            raise RuntimeError("Install the WASM runtime with `python -m pip install wasmtime`.") from exc

        wasm = (asset_dir / "libscore.wasm").read_bytes()
        score_data = (asset_dir / "scores.dat").read_bytes() + b"\0"
        verify_bytes(wasm, ASSET_SHA256["libscore.wasm"], "iCipa WebAssembly")
        verify_bytes(score_data[:-1], ASSET_SHA256["scores.dat"], "iCipa score data")

        engine = wasmtime.Engine()
        self.store = wasmtime.Store(engine)
        module = wasmtime.Module(engine, wasm)
        linker = wasmtime.Linker(engine)
        memory_type = wasmtime.MemoryType(wasmtime.Limits(2, None))
        self.memory = wasmtime.Memory(self.store, memory_type)
        linker.define(self.store, "env", "memory", self.memory)
        loader_type = wasmtime.FuncType([wasmtime.ValType.i32()], [])

        def fill_score_data(caller: wasmtime.Caller, address: int) -> None:
            self.memory.write(caller, score_data, address)

        loader = wasmtime.Func(self.store, loader_type, fill_score_data, access_caller=True)
        linker.define(self.store, "env", "fill_score_dat_buffer", loader)
        self.exports = linker.instantiate(self.store, module).exports(self.store)
        allocate = self.exports["alloc_string"]
        self.buffers = (allocate(self.store, BUFFER_SIZE), allocate(self.store, BUFFER_SIZE))

    def score_pair(
        self, sequence_x: bytes, sequence_y: bytes
    ) -> tuple[float, float, float, int, str]:
        for address, sequence in zip(self.buffers, (sequence_x, sequence_y)):
            self.memory.write(self.store, sequence + b"\0", address)

        left, right = self.buffers
        flags = (7, 1, 0)  # Frozen benchmark settings: shift, trim, and parallel orientation.
        results = []
        for name in ENGINES:
            address = self.exports[name](self.store, left, BUFFER_SIZE, right, BUFFER_SIZE, *flags)
            raw, alignment, orientation_code = RESULT.unpack(
                self.memory.read(self.store, address, address + RESULT.size)
            )
            if not math.isfinite(raw) or orientation_code not in (0, 1):
                raise ValueError(f"{name} returned an invalid result")
            results.append((-raw, alignment, orientation_code))
        icipa, alignment, orientation_code = results[0]
        partner_orientation = "parallel" if orientation_code == 0 else "antiparallel"
        return icipa, results[1][0], results[2][0], alignment, partner_orientation


def encode_sequence(value: str | None) -> bytes:
    sequence = (value or "").strip().upper()
    if len(sequence) != 29 or set(sequence) - ALPHABET or not all(
        sequence[position] in "IN"
        and sequence[position + 3] == "L"
        and sequence[position - 1] in "EK"
        and sequence[position + 4] in "EK"
        for position in CORE_POSITIONS
    ):
        raise ValueError("expected a synthetic 29-residue NGB2H four-heptad sequence in f register")
    return sequence.encode("ascii")


def score_measured_library(stage: Path, library: str) -> None:
    """Compute the published baseline for a byte-verified assay library."""
    if library not in {"ccng1", "ccmax"}:
        raise ValueError("Expected one of the two archived assay libraries")
    input_name = f"{library}_pairs.csv"
    pairs = stage / input_name
    verify_bytes(pairs.read_bytes(), INPUT_SHA256[input_name], input_name)
    scorer = PublishedScorer(stage)
    with pairs.open(encoding="utf-8", newline="") as source, (stage / f"{library}_scores.csv").open(
        "w", encoding="utf-8", newline=""
    ) as output:
        reader = csv.DictReader(source)
        writer = csv.writer(output)
        writer.writerow(SEQUENCE_COLUMNS + SCORE_COLUMNS)
        for row in reader:
            left, right = (encode_sequence(row[name]) for name in SEQUENCE_COLUMNS)
            scores = scorer.score_pair(left, right)
            writer.writerow((row["sequence_x"], row["sequence_y"], *scores))
