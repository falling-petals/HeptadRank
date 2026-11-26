"""Recompute the matched CCmax table and two diagnostics from measured public pairs."""

import argparse
import json
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd

from analyze_ccng1_position_control import fit_fold, per_target, stability, summarize_losses
from coil_pilot import DATA, ROOT, distinct_chains, face, split_libraries
from ingest_ngb2h import REVISION
from prepare_sources import prepare_sources
from release_inputs import INPUT_SHA256
from score_matched_kernel import ENDPOINTS, MODELS, archived_endpoint, summarize, target_metrics
from tag_pair_kernel import pair_kernel_scores
from within_target_rank import sha, token


PAIR = ["a", "b"]


def matched_pairs(train, query):
    predictions, diagnostics = pair_kernel_scores(train, query.drop(columns="interaction_score"))
    pairs = query[["left", "right"]].apply(lambda column: column.map(token))
    pairs.columns = PAIR
    pairs = pairs.assign(pilot_observed=query.interaction_score).join(predictions)
    # The original analysis serialized these values to twelve significant digits.
    for column in ("iCipa", "A", "pilot_observed"):
        pairs[column] = pairs[column].map(lambda value: float(f"{value:.12g}"))
    pairs = pairs.merge(archived_endpoint(), on=PAIR, validate="one_to_one")
    columns = [*PAIR, *ENDPOINTS.values(), *MODELS]
    pairs = pairs[columns].sort_values(PAIR, ignore_index=True)
    if len(pairs) != 4348 or not np.isfinite(pairs[columns[2:]].to_numpy()).all():
        raise ValueError("Expected 4,348 matched pairs with finite scores and two endpoints")
    return pairs, diagnostics


def position_control(train, query, matched, output):
    interfaces = sorted({face(s) for s in distinct_chains(train)},
                        key=lambda interface: token("TargetBind-C-1/" + interface))
    if len(interfaces) != 168:
        raise ValueError("Unexpected CCNG1 interface count")
    folds = {interface: index % 3 for index, interface in enumerate(interfaces)}
    left = train.left.map(face).map(folds)
    right = train.right.map(face).map(folds)
    runs = [fit_fold(f"fold_{k+1}", train[(left != k) & (right != k)], train[(left == k) & (right == k)])
            for k in range(3)]
    fold_pairs = pd.concat([pairs for pairs, _ in runs], ignore_index=True)
    contrasts = pd.concat([weights for _, weights in runs], ignore_index=True)
    targets = per_target(fold_pairs)
    if len(fold_pairs) != 2020 or targets.loc[targets.eligible, "target"].nunique() != 412:
        raise ValueError("Unexpected held-out CCNG1 coverage")
    complete = pd.concat([targets, targets.assign(split="pooled")], ignore_index=True)
    summary = summarize_losses(complete)

    shared, _ = fit_fold("CCmax", train, query)
    joined = matched.merge(shared[[*PAIR, "shared"]], on=PAIR, validate="one_to_one")
    if len(joined) != len(matched):
        raise ValueError("Shared-position control did not cover every matched pair")
    comparison = pd.concat([
        joined[[*PAIR, "iCipa", "shared", "A"]].assign(split=split, observed=joined[endpoint])
        for split, endpoint in ENDPOINTS.items()
    ], ignore_index=True)
    ccmax_summary = summarize_losses(per_target(comparison))
    output.mkdir(parents=True, exist_ok=True)
    summary.to_csv(output / "summary.csv", index=False)
    ccmax_summary.to_csv(output / "ccmax_summary.csv", index=False)
    contrasts.to_csv(output / "position_contrasts.csv", index=False)
    diagnostics = stability(contrasts)
    (output / "audit.json").write_text(json.dumps({"coefficient_diagnostics": diagnostics}, indent=2) + "\n",
                                       encoding="utf8")
    return {"heldout_pairs": len(fold_pairs), "eligible_targets": 412, **diagnostics}


def verify_summaries(output: Path, expected: Path) -> dict[str, int]:
    """Compare regenerated table and plot values with compact reference summaries."""
    files = {
        "matched/summary.csv": ["split", "model"],
        "selection_loss/summary.csv": ["split", "baseline"],
        "position_control/summary.csv": ["split", "model"],
        "position_control/ccmax_summary.csv": ["split", "model"],
        "position_control/position_contrasts.csv": ["split", "heptad", "family", "category"],
    }
    checks = {}
    for name, keys in files.items():
        actual, reference = (pd.read_csv(path / name, float_precision="round_trip").set_index(keys).sort_index()
                             for path in (output, expected))
        pd.testing.assert_frame_equal(actual, reference, check_dtype=False, atol=1e-9, rtol=0)
        checks[name] = len(actual)

    measured = pd.read_csv(output / "selection_loss/per_target.csv", float_precision="round_trip")
    reference = pd.read_csv(expected / "figure3_points.csv", float_precision="round_trip")
    columns = ["baseline", "loss_reduction"]
    plotted = measured.loc[measured.split.eq("matched_paper_endpoint") & measured.pick_changed, columns]
    pd.testing.assert_frame_equal(plotted.sort_values(columns, ignore_index=True), reference, atol=1e-9, rtol=0)
    checks["Figure 3 points"] = len(plotted)

    diagnostics, reference = (json.loads((path / "position_control/audit.json").read_bytes())["coefficient_diagnostics"]
                              for path in (output, expected))
    for key in ("same_direction_all_folds", "total_contrasts", "minimum_training_support"):
        np.testing.assert_equal(diagnostics[key], reference[key])
    for key, value in reference["fold_correlations"].items():
        np.testing.assert_allclose(diagnostics["fold_correlations"][key], value, atol=1e-9, rtol=0)
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=ROOT / "outputs", type=Path,
                        help="new directory for benchmark outputs (default: outputs)")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("--output must point to a new directory")
    prepare_sources(DATA)
    train, cold, _ = split_libraries(True)
    query = cold.loc[cold.both_faces_new].reset_index(drop=True)
    if (len(train), len(query)) != (6221, 4418):
        raise ValueError("Unexpected CCNG1 training or CCmax holdout count")
    if {face(s) for s in distinct_chains(train)} & {face(s) for s in distinct_chains(query)}:
        raise ValueError("An interface occurs in both CCNG1 training and CCmax evaluation")
    pairs, support = matched_pairs(train, query)
    targets = target_metrics(pairs)
    matched = args.output / "matched"
    matched.mkdir(parents=True)
    pairs.to_csv(matched / "pairs.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    targets.to_csv(matched / "per_target.csv", index=False)
    summary = summarize(targets)
    summary.to_csv(matched / "summary.csv", index=False)
    print(summary.to_string(index=False), flush=True)
    subprocess.run([sys.executable, str(ROOT / "scripts/analyze_ccmax_selection_loss.py"),
                    "--archive", str(matched), "--output", str(args.output / "selection_loss")], check=True)
    control = position_control(train, query, pairs, args.output / "position_control")
    checks = verify_summaries(args.output, ROOT / "expected")
    audit = {
        "ngb2h_revision": REVISION,
        "reconstructed_input_sha256": INPUT_SHA256,
        "python": sys.version.split()[0],
        "dependencies": {name: version(name) for name in
                         ("numpy", "pandas", "scipy", "scikit-learn", "openpyxl", "wasmtime")},
        "training_pairs": len(train),
        "strict_ccmax_pairs": len(query),
        "matched_ccmax_pairs": len(pairs),
        "matched_ccmax_targets": targets.target.nunique(),
        "kernel_fit_diagnostics": support,
        "position_control": control,
        "reference_rows_verified": checks,
        "output_sha256": {str(path.relative_to(args.output)): sha(path)
                          for path in sorted(args.output.rglob("*")) if path.is_file()},
    }
    (args.output / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf8")
    print(json.dumps({"reference_rows_verified": checks}), flush=True)


if __name__ == "__main__":
    main()
