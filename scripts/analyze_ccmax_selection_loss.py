"""Compare first-choice signal loss using the frozen matched CCmax archive."""

import argparse
import csv
import gzip
import json
from collections import defaultdict
from hashlib import sha256
from math import fsum, isfinite
from pathlib import Path
from statistics import mean, median


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "results/coil_submission/matched"
OUTPUT = ROOT / "results/ccmax_selection_loss"
ENDPOINTS = {
    "matched_paper_endpoint": "paper_observed",
    "matched_pilot_endpoint": "pilot_observed",
}
BASELINES = ("iCipa-paper", "iCipa")
MODELS = ("A", *BASELINES)
EPS = 1e-12


def read_candidate_pools(path):
    pools = defaultdict(dict)
    fields = (*ENDPOINTS.values(), *MODELS)
    with gzip.open(path, "rt", newline="", encoding="utf8") as handle:
        for row in csv.DictReader(handle):
            a, b = row["a"], row["b"]
            values = {key: float(row[key]) for key in fields}
            if a == b or b in pools[a] or not all(map(isfinite, values.values())):
                raise ValueError("Archive contains a self-pair, a duplicate or a nonfinite value")
            pools[a][b] = values
            pools[b][a] = values
    return pools


def read_locked_picks(path):
    picks = {}
    with path.open(newline="", encoding="utf8") as handle:
        for row in csv.DictReader(handle):
            if row["model"] in MODELS and row["eligible"] == "True":
                key = (row["split"], row["target"], row["model"])
                if key in picks:
                    raise ValueError("Duplicate locked selection")
                picks[key] = frozenset(row["best_set"].split("|"))
    return picks


def target_rows(pools, locked):
    for target, pool in sorted(pools.items()):
        if len(pool) < 5:
            continue
        maxima = {model: max(row[model] for row in pool.values()) for model in MODELS}
        picks = {
            model: {candidate for candidate, row in pool.items() if row[model] == maxima[model]}
            for model in MODELS
        }
        for split, signal in ENDPOINTS.items():
            for model in MODELS:
                if picks[model] != locked[(split, target, model)]:
                    raise ValueError(f"Stored top set disagrees with archived {model} scores")
            best_signal = max(row[signal] for row in pool.values())
            a_signal = [pool[p][signal] for p in sorted(picks["A"])]
            a_mean = mean(a_signal)
            for baseline in BASELINES:
                b_signal = [pool[p][signal] for p in sorted(picks[baseline])]
                b_mean = mean(b_signal)
                changed = picks["A"] != picks[baseline]
                yield {
                    "split": split,
                    "baseline": baseline,
                    "target": target,
                    "candidate_count": len(pool),
                    "pick_changed": changed,
                    "baseline_top_count": len(b_signal),
                    "heptadrank_top_count": len(a_signal),
                    "best_observed": best_signal,
                    "baseline_observed": b_mean,
                    "heptadrank_observed": a_mean,
                    "baseline_loss": best_signal - b_mean,
                    "heptadrank_loss": best_signal - a_mean,
                    "loss_reduction": a_mean - b_mean,
                    "tie_break_lower": min(a_signal) - max(b_signal) if changed else 0.0,
                    "tie_break_upper": max(a_signal) - min(b_signal) if changed else 0.0,
                }


def summarize(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["split"], row["baseline"]].append(row)
    for (split, baseline), group in sorted(grouped.items()):
        gains = [row["loss_reduction"] for row in group]
        changed_gains = [row["loss_reduction"] for row in group if row["pick_changed"]]
        n = len(group)
        gain_sum = fsum(gains)
        yield {
            "split": split,
            "baseline": baseline,
            "targets": n,
            "changed": len(changed_gains),
            "signal_higher": sum(value > EPS for value in gains),
            "signal_lower": sum(value < -EPS for value in gains),
            "signal_equal": sum(abs(value) <= EPS for value in gains),
            "baseline_mean_loss": mean(row["baseline_loss"] for row in group),
            "heptadrank_mean_loss": mean(row["heptadrank_loss"] for row in group),
            "mean_loss_reduction": mean(gains),
            "baseline_median_loss": median(row["baseline_loss"] for row in group),
            "heptadrank_median_loss": median(row["heptadrank_loss"] for row in group),
            "median_reduction_on_changed": median(changed_gains) if changed_gains else 0.0,
            "min_reduction": min(gains),
            "max_reduction": max(gains),
            "smallest_mean_if_one_target_removed": (gain_sum - max(gains)) / (n - 1),
            "largest_mean_if_one_target_removed": (gain_sum - min(gains)) / (n - 1),
            "arbitrary_tie_break_lower_mean": mean(row["tie_break_lower"] for row in group),
            "arbitrary_tie_break_upper_mean": mean(row["tie_break_upper"] for row in group),
        }


def write_csv(path, rows):
    temp_path = path.with_suffix(".tmp")
    with temp_path.open("w", newline="", encoding="utf8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temp_path.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    pairs = args.archive / "pairs.csv.gz"
    picks = args.archive / "per_target.csv"
    pools = read_candidate_pools(pairs)
    locked = read_locked_picks(picks)
    rows = list(target_rows(pools, locked))
    summary = list(summarize(rows))
    pair_count = sum(map(len, pools.values())) // 2
    if pair_count != 4348 or len(summary) != 4 or any(row["targets"] != 284 for row in summary):
        raise ValueError("Expected 4,348 measured pairs and 284 targets in each of four comparisons")
    if len(locked) != 284 * len(MODELS) * len(ENDPOINTS):
        raise ValueError("Unexpected locked-selection coverage")

    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "per_target.csv", rows)
    write_csv(args.output / "summary.csv", summary)
    manifest = {
        "analysis": "Post hoc analysis of frozen predictions and previously reported measurements",
        "input_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in (pairs, picks)},
        "measured_unordered_pairs": pair_count,
        "endpoints": ENDPOINTS,
        "locked_top_sets_verified": len(locked),
        "tie_rule": "Average measured signal over all tied predicted first choices",
        "tie_sensitivity": "Choose a single arbitrary member of each top set, sharing the choice for identical sets",
        "loss": "Best measured signal among the target's candidates minus selected measured signal",
        "uncertainty": "Leave-one-target ranges and tie bounds are descriptive, not confidence intervals",
    }
    (args.output / "audit.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf8")
    print(f"Verified {len(locked)} frozen top sets across {pair_count} measured pairs")
    for row in summary:
        print(
            f"{row['split']}, {row['baseline']:<11}: "
            f"{row['baseline_mean_loss']:.5f} -> {row['heptadrank_mean_loss']:.5f}; "
            f"gain {row['mean_loss_reduction']:+.5f}, "
            f"{row['signal_higher']}/{row['signal_lower']}/{row['signal_equal']} (higher/lower/tied)"
        )


if __name__ == "__main__":
    main()
