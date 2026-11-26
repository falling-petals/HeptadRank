"""Construct the published CCmax endpoint and evaluate the matched pools."""

import numpy as np
import pandas as pd

from coil_metrics import _target_metrics
from coil_pilot import DATA
from within_target_rank import token


MODELS = ["iCipa-paper", "iCipa", "A", "iCipa+pair_kernel", "A+pair_kernel"]
ENDPOINTS = {
    "matched_paper_endpoint": "paper_observed",
    "matched_pilot_endpoint": "pilot_observed",
}
PAIR = ["a", "b"]


def archived_endpoint() -> pd.DataFrame:
    archive = pd.read_csv(DATA / "ccmax_archived_icipa.csv").rename(
        columns={"icipa_score": "iCipa-paper"}
    )
    assay = pd.read_csv(DATA / "ccmax_pairs.csv", usecols=[
        "protein_x", "protein_y", "sequence_x", "sequence_y", "median_rna_dna", "barcode_count",
    ])
    rows = archive.merge(assay, on=["protein_x", "protein_y"], validate="one_to_one")
    rows[["left", "right"]] = np.sort(rows[["sequence_x", "sequence_y"]].to_numpy(), axis=1)
    rows["weighted_ratio"] = rows.barcode_count * rows.median_rna_dna
    groups = rows.groupby(["left", "right"], sort=True)
    if groups["iCipa-paper"].nunique().ne(1).any():
        raise ValueError("Reciprocal archived predictions disagree")
    endpoint = groups.agg(**{
        "iCipa-paper": ("iCipa-paper", "first"),
        "total": ("weighted_ratio", "sum"),
        "barcodes": ("barcode_count", "sum"),
    }).reset_index()
    endpoint = endpoint.loc[endpoint.total.gt(0)].copy()
    endpoint["paper_observed"] = np.log(endpoint.total / endpoint.barcodes)
    endpoint["a"] = endpoint.left.map(token)
    endpoint["b"] = endpoint.right.map(token)
    return endpoint[PAIR + ["iCipa-paper", "paper_observed"]]


def target_metrics(pairs: pd.DataFrame) -> pd.DataFrame:
    directed = pd.concat([
        pairs.rename(columns={"a": "target", "b": "partner"}),
        pairs.rename(columns={"b": "target", "a": "partner"}),
    ], ignore_index=True)
    if directed.target.nunique() != 284 or directed.duplicated(["target", "partner"]).any():
        raise ValueError("Expected 284 targets and unique directed candidates")
    rows = []
    for target, candidates in directed.groupby("target", sort=True):
        for model in MODELS:
            predicted = candidates[model]
            best_set = "|".join(sorted(candidates.loc[predicted.eq(predicted.max()), "partner"]))
            for split, endpoint in ENDPOINTS.items():
                values = _target_metrics(pd.DataFrame({
                    "observed": candidates[endpoint], "predicted": predicted,
                }))
                rows.append({"split": split, "target": target, "model": model, "best_set": best_set, **values})
    per_target = pd.DataFrame(rows).sort_values(["split", "target", "model"], ignore_index=True)
    if not per_target.eligible.all():
        raise ValueError("An original target lost eligibility after matching")
    return per_target


def summarize(targets: pd.DataFrame) -> pd.DataFrame:
    return targets.groupby(["split", "model"], sort=True, as_index=False).agg(
        n_target_groups=("target", "size"),
        n_targets=("eligible", "sum"),
        n_assay_constant=("assay_constant", "sum"),
        n_spearman=("spearman_rho", "count"),
        rank1_percentile=("rank1_percentile", "mean"),
        top_decile_hit=("top_decile_hit", "mean"),
        spearman_rho=("spearman_rho", "mean"),
    )
