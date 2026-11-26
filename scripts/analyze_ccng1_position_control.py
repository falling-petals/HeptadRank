"""Compare position-aware and shared coefficients on archived assay pairs."""

from itertools import combinations

import numpy as np
import pandas as pd
from sklearn.feature_extraction import DictVectorizer
from sklearn.linear_model import LinearRegression, Ridge

from coil_metrics import _target_metrics
from coil_pilot import distinct_chains, face, features
from within_target_rank import summarize, token


ALPHA = 20.0
POSITION_COUNT = 4
SCORE = "icipa_score"
MODELS = ("iCipa", "shared", "A")


def shared_features(position):
    totals = {}
    for name, count in position.items():
        category = name.split("-", 1)[1]
        totals[category] = totals.get(category, 0) + count
    return totals


def fit_fold(split, train, query):
    if {face(s) for s in distinct_chains(train)} & {face(s) for s in distinct_chains(query)}:
        raise ValueError(f"Training and evaluation interfaces overlap in {split}")
    train_features = [features(a, b)[0] for a, b in zip(train.left, train.right)]
    query_features = [features(a, b)[0] for a, b in zip(query.left, query.right)]
    calibration = LinearRegression().fit(train[[SCORE]], train.interaction_score)
    if calibration.coef_[0] <= 0:
        raise ValueError("The frozen baseline calibration must preserve rank order")
    residual = train.interaction_score.to_numpy() - calibration.predict(train[[SCORE]])
    baseline = calibration.predict(query[[SCORE]])

    encoder = DictVectorizer()
    x = encoder.fit_transform(train_features)
    separate = Ridge(alpha=ALPHA, solver="lsqr", tol=1e-8).fit(x, residual)
    details = pd.DataFrame({
        "feature": encoder.get_feature_names_out(),
        "training_pairs_with_feature": x.getnnz(axis=0),
        "coefficient": separate.coef_,
    })
    details[["heptad", "family", "category"]] = details.feature.str.split("-", n=2, expand=True)
    if len(details) != 24 or not details.groupby(["family", "category"]).heptad.nunique().eq(POSITION_COUNT).all():
        raise ValueError("The tied-weight penalty requires the same feature support at every position")
    within_block = details.groupby(["heptad", "family"]).coefficient.transform("mean")
    details["block_centered"] = details.coefficient - within_block
    across_positions = details.groupby(["family", "category"]).block_centered.transform("mean")
    details["position_contrast"] = details.block_centered - across_positions
    details["heptad"] = details.heptad.str[1:].astype(int) + 1

    tied = DictVectorizer()
    x_tied = tied.fit_transform([shared_features(row) for row in train_features])
    # A single common coefficient replaces four equal coefficients in the original penalty.
    shared = Ridge(alpha=POSITION_COUNT * ALPHA, solver="lsqr", tol=1e-8).fit(x_tied, residual)
    tied_query = tied.transform([shared_features(row) for row in query_features])
    scores = pd.DataFrame({
        "split": split,
        "a": query.left.map(token).to_numpy(),
        "b": query.right.map(token).to_numpy(),
        "observed": query.interaction_score.to_numpy(),
        "iCipa": query.icipa_score.to_numpy(),
        "shared": baseline + shared.predict(tied_query),
        "A": baseline + separate.predict(encoder.transform(query_features)),
    })
    contrasts = details.assign(split=split).drop(columns=["feature", "coefficient", "block_centered"])
    return scores, contrasts


def per_target(pairs):
    directed = pd.concat([
        pairs.rename(columns={a: "target", b: "partner"}) for a, b in (("a", "b"), ("b", "a"))
    ], ignore_index=True)
    if directed.duplicated(["split", "target", "partner"]).any():
        raise ValueError("Repeated candidate in the frozen validation split")
    rows = []
    for (split, target), group in directed.groupby(["split", "target"]):
        for model in MODELS:
            values = _target_metrics(group[["observed", model]].rename(columns={model: "predicted"}))
            selected = group[group[model].eq(group[model].max())]
            rows.append({
                "split": split,
                "target": target,
                "model": model,
                "best_set": "|".join(sorted(selected.partner)),
                "selection_loss": group.observed.max() - selected.observed.mean(),
                **values,
            })
    return pd.DataFrame(rows)


def stability(contrasts):
    grid = contrasts.pivot(index=["family", "category", "heptad"], columns="split", values="position_contrast")
    homogeneous = grid.gt(0).all(axis=1) | grid.lt(0).all(axis=1)
    return {
        "same_direction_all_folds": int(homogeneous.sum()),
        "total_contrasts": len(grid),
        "fold_correlations": {
            f"{a}/{b}": float(grid[a].corr(grid[b])) for a, b in combinations(grid.columns, 2)
        },
        "minimum_training_support": int(contrasts.training_pairs_with_feature.min()),
    }


def summarize_losses(targets):
    summary = summarize(targets)
    losses = targets.loc[targets.eligible].groupby(["split", "model"]).selection_loss.mean()
    return summary.join(losses, on=["split", "model"])
