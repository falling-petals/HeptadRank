"""First-choice metrics for fixed, previously measured candidate pools."""

import math

import numpy as np
import pandas as pd


MIN_CANDIDATES = 5
METRICS = ["rank1_percentile", "top_decile_hit", "spearman_rho"]


def _target_metrics(group: pd.DataFrame) -> dict[str, object]:
    observed = group["observed"]
    predicted = group["predicted"]
    n_candidates = len(group)
    eligible = n_candidates >= MIN_CANDIDATES
    assay_constant = observed.nunique() == 1
    predictor_constant = predicted.nunique() == 1
    result = {
        "n_candidates": n_candidates,
        "eligible": eligible,
        "assay_constant": assay_constant,
        "predictor_constant": predictor_constant,
        **dict.fromkeys(METRICS, np.nan),
    }
    if not eligible:
        return result

    observed_ranks = observed.rank(method="average", ascending=False)
    predicted_best = predicted.eq(predicted.max())
    percentile = (n_candidates - observed_ranks) / (n_candidates - 1)
    result["rank1_percentile"] = percentile[predicted_best].mean()

    n_top = math.ceil(n_candidates / 10)
    cutoff = observed.nlargest(n_top).iloc[-1]
    above_cutoff = observed.gt(cutoff)
    at_cutoff = observed.eq(cutoff)
    cutoff_credit = (n_top - above_cutoff.sum()) / at_cutoff.sum()
    top_credit = above_cutoff.astype(float) + at_cutoff * cutoff_credit
    result["top_decile_hit"] = top_credit[predicted_best].mean()

    if not assay_constant:
        result["spearman_rho"] = 0.0
        if not predictor_constant:
            predicted_ranks = predicted.rank(method="average", ascending=False)
            result["spearman_rho"] = np.corrcoef(observed_ranks, predicted_ranks)[0, 1]
    return result
