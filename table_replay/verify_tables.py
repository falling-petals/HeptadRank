"""Verify all eight Results tables from frozen per-target metrics."""

import argparse
import csv
import re
from collections import defaultdict
from math import isclose
from pathlib import Path
from statistics import mean


ROOT = Path(__file__).resolve().parent

WEB = "Web iCipa"
ARCHIVE = "Archived iCipa"
A = "HeptadRank (ours)"
WEB_KERNEL = "Web iCipa + kernel"
A_KERNEL = "HeptadRank + kernel (ours)"
MODELS = [(WEB, "iCipa"), (A, "A"), (WEB_KERNEL, "iCipa+pair_kernel"), (A_KERNEL, "A+pair_kernel")]
PAPER = "matched/matched_paper_endpoint"
S5 = "matched/matched_pilot_endpoint"
FACE = "full/both_faces_new"
EPS = 1e-12


def load_targets(path):
    groups = defaultdict(dict)
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            group = (row["cohort"], row["model"])
            target = row["target"]
            if target in groups[group]:
                raise ValueError(f"Duplicate target in {group}")
            groups[group][target] = row
    return dict(groups)


def mean_field(targets, field):
    return mean(float(row[field]) for row in targets.values() if row[field])


def outcomes(targets, include_spearman=False):
    metrics = [mean_field(targets, "rank1_percentile") * 100,
               mean_field(targets, "top_decile_hit") * 100]
    if include_spearman:
        metrics.append(mean_field(targets, "spearman_rho"))
    return metrics


def paired_metrics(model_targets, baseline_targets):
    if model_targets.keys() != baseline_targets.keys():
        raise ValueError("Paired models must have the same eligible targets")
    changed = 0
    better = worse = same = 0
    rank_deltas = []
    hit_deltas = []
    for target, model in model_targets.items():
        baseline = baseline_targets[target]
        if model["n_candidates"] != baseline["n_candidates"]:
            raise ValueError(f"Different pool sizes for target {target}")
        if not model["pick"] or not baseline["pick"]:
            raise ValueError(f"Missing paired pick identifier for target {target}")
        pick_changed = model["pick"] != baseline["pick"]
        rank_delta = float(model["rank1_percentile"]) - float(baseline["rank1_percentile"])
        hit_delta = float(model["top_decile_hit"]) - float(baseline["top_decile_hit"])
        if pick_changed:
            changed += 1
            better += rank_delta > EPS
            worse += rank_delta < -EPS
            same += abs(rank_delta) <= EPS
        elif abs(rank_delta) > EPS or abs(hit_delta) > EPS:
            raise ValueError(f"Unchanged pick gave a different outcome for {target}")
        rank_deltas.append(rank_delta)
        hit_deltas.append(hit_delta)
    return changed, (better, worse, same), mean(rank_deltas) * 100, mean(hit_deltas) * 100


def metric_block(rows, formats):
    """Format metric cells and find the maximum in each comparable column."""
    maxima = [max(row[1][column] for row in rows) for column in range(len(formats))]
    result = []
    for labels, values in rows:
        cells = []
        for value, best, display in zip(values, maxima, formats, strict=True):
            cell = display(value)
            if isclose(value, best, rel_tol=0.0, abs_tol=EPS):
                cell = f"**{cell}**"
            cells.append(cell)
        result.append([*labels, *cells])
    return result


def two_decimals(value):
    return f"{value:.2f}"


def rank_and_hit_block(rows):
    return metric_block(rows, [two_decimals, two_decimals])


def rank_hit_and_rho_block(rows):
    return metric_block(rows, [two_decimals, two_decimals, lambda value: f"{value:.3f}"])


def matched_table(groups):
    models = [(ARCHIVE, "iCipa-paper"), *MODELS]
    return metric_block([
        ([label], outcomes(groups[PAPER, model]) + outcomes(groups[S5, model]))
        for label, model in models
    ], [two_decimals] * 4)


def full_table(groups, models):
    return rank_hit_and_rho_block([
        ([label], outcomes(groups[FACE, model], include_spearman=True))
        for label, model in models
    ])


def cv_table(groups):
    result = []
    fold_keys = ["cv/fold_1", "cv/fold_2", "cv/fold_3"]
    for split, label in zip([*fold_keys, "pooled"], ["Fold 1", "Fold 2", "Fold 3", "Pooled"], strict=True):
        rows = []
        for _, model in MODELS:
            if split == "pooled":
                targets = {(fold, target): row for fold in fold_keys for target, row in groups[fold, model].items()}
            else:
                targets = groups[split, model]
            rows.append(([], outcomes(targets)))
        result.append([f"{label} ({len(targets)})", *(" / ".join(pair) for pair in rank_and_hit_block(rows))])
    return result


def subset_table(groups):
    scenarios = [
        ("full/both_sequences_new", "Both sequences unseen"),
        ("sensitivity/five_barcodes_both_directions", "Barcode support"),
        ("sensitivity/two_or_more_changes", "Interface distance"),
        ("sensitivity/both_filters", "Both filters"),
    ]
    result = []
    for split, label in scenarios:
        rows = []
        for name, model in [(WEB, "iCipa"), (A, "iCipa+position")]:
            targets = groups[split, model]
            rows.append(([label, str(len(targets)), name], outcomes(targets)))
        result.extend(rank_and_hit_block(rows))
    return result


def paired_table(groups):
    contrasts = [
        ("HeptadRank vs archived iCipa", "A", "iCipa-paper"),
        ("HeptadRank vs web iCipa", "A", "iCipa"),
        ("Kernel added to HeptadRank", "A+pair_kernel", "A"),
    ]
    result = []
    for split, label in [(PAPER, "Figure 4e"), (S5, "Table S5")]:
        for contrast, model, baseline in contrasts:
            changed, counts, rank_delta, hit_delta = paired_metrics(groups[split, model], groups[split, baseline])
            result.append([label, contrast, str(changed), " / ".join(map(str, counts)),
                           f"{rank_delta:+.2f}" if abs(rank_delta) > EPS else "0.00",
                           f"{hit_delta:+.2f}" if abs(hit_delta) > EPS else "0.00"])
    return result


def cc1_table(groups):
    return metric_block([
        ([label], outcomes(groups["cc1/full", model]) + outcomes(groups["cc1/backup", model]))
        for label, model in MODELS
    ], [two_decimals] * 4)


def panel_pool_row(panel, pool, model_targets, include_kernel=True):
    rows = []
    for targets in model_targets:
        credit = sum(float(row["top_decile_hit"]) for row in targets.values())
        rows.append(([], [mean_field(targets, "rank1_percentile") * 100, credit]))
    count = len(model_targets[0])
    if any(targets.keys() != model_targets[0].keys() for targets in model_targets):
        raise ValueError(f"Models compared on different sets of {panel} targets")
    cells = metric_block(rows, [two_decimals, lambda credit: f"{credit:g} of {count}"])
    row = [panel, pool, *(" / ".join(cell) for cell in cells)]
    if not include_kernel:
        row.append("—")
    return row


def controls_table(groups):
    result = []
    for panel in ["CCmax-P", "Plaper-CD"]:
        for scope, label in [("all_measured", "Full"), ("off_cognate", "Backup")]:
            targets = [groups[f"controls/{panel}/primary/{scope}", model] for model in ["iCipa", "A", "A+pair_kernel"]]
            result.append(panel_pool_row(panel, label, targets))
    for scope, label in [("all_mapped", "Expanded"), ("published_fig2e", "Fig. 2e")]:
        targets = [groups[f"mp3/{scope}", model] for model in ["iCipa", "HeptadRank"]]
        result.append(panel_pool_row("MP3-seq", label, targets, include_kernel=False))
    return result


def compute_tables(groups):
    method_header = ["Method", "Rank ↑", "Hit (%) ↑", "Mean ρ ↑"]
    return [
        (["Method", "Fig. 4e rank ↑", "Fig. 4e hit (%) ↑", "Table S5 rank ↑", "Table S5 hit (%) ↑"],
         matched_table(groups)),
        (method_header, full_table(groups, [("Potapov", "Potapov"), ("bCipa", "bCipa"),
                                    (WEB, "iCipa"), (A, "iCipa+position")])),
        (["Fold (targets)", *(label for label, _ in MODELS)], cv_table(groups)),
        (["CCmax cohort", "Targets", "Method", "Rank ↑", "Hit (%) ↑"], subset_table(groups)),
        (["Readout", "Comparison", "Changed", "Better / worse / same", "Δ rank (points)", "Δ hit (pp)"],
         paired_table(groups)),
        (method_header, full_table(groups, [(WEB, "iCipa"), ("iCipa + adjacent", "iCipa+adjacent"),
                                    ("iCipa + position + adjacent", "iCipa+both"), (A, "iCipa+position")])),
        (["Method", "Full rank ↑", "Full hit (%) ↑", "Backup rank ↑", "Backup hit (%) ↑"], cc1_table(groups)),
        (["Panel", "Pool", WEB, A, A_KERNEL], controls_table(groups)),
    ]


def split_cells(line):
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def reference_tables(path):
    text = path.read_text(encoding="utf-8")
    sections = re.split(r"^\*\*Table (\d+)\.\*\*[ \t]*$", text, flags=re.M)
    if sections[0].strip() or sections[1::2] != [str(number) for number in range(1, 9)]:
        raise ValueError("Expected one heading for each Results table in order from 1 through 8")
    return [[split_cells(line) for line in block.strip().splitlines()] for block in sections[2::2]]


def check_tables(path, expected):
    for number, (table, (header, rows)) in enumerate(zip(reference_tables(path), expected, strict=True), 1):
        if len(table) != len(rows) + 2:
            raise ValueError(f"Table {number} has {len(table) - 2} data rows, expected {len(rows)}")
        if len(table[1]) != len(header) or not all(re.fullmatch(r":?-{3,}:?", cell) for cell in table[1]):
            raise ValueError(f"Table {number} has an invalid Markdown header separator")
        for index, (actual, reference) in enumerate(zip([table[0], *table[2:]], [header, *rows], strict=True)):
            if len(actual) != len(reference):
                raise ValueError(f"Table {number}, row {index} has {len(actual)} columns, expected {len(reference)}")
            for field, value, wanted in zip(header, actual, reference, strict=True):
                if value != wanted:
                    raise ValueError(f"Table {number}, row {index}, '{field}': found {value!r}, expected {wanted!r}")
        print(f"Table {number}: verified {len(rows)} rows, {len(header)} columns, and bold formatting.")


def print_tables(expected):
    for number, (header, rows) in enumerate(expected, 1):
        print(f"**Table {number}.**\n")
        separator = ["---" if column in {"Method", "Fold (targets)", "CCmax cohort", "Readout",
                                         "Comparison", "Panel", "Pool"} else "---:" for column in header]
        print("\n".join(f"| {' | '.join(row)} |" for row in [header, separator, *rows]))
        print()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true", help="write computed Markdown tables")
    args = parser.parse_args()
    try:
        tables = compute_tables(load_targets(ROOT / "per_target.csv"))
        if args.emit:
            print_tables(tables)
        else:
            check_tables(ROOT / "expected_tables.md", tables)
    except (KeyError, ValueError, OSError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
