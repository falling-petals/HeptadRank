"""Stable identifiers and grouped summaries for the measured benchmark."""

import hashlib

from coil_metrics import METRICS


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def token(s):
    return hashlib.sha256(s.encode("ascii")).hexdigest()


def summarize(metrics):
    eligible = metrics.loc[metrics.eligible]
    counts = eligible.groupby(["split", "model"]).size().rename("targets")
    if counts.empty or not counts.unstack().nunique(axis=1).eq(1).all():
        raise ValueError("Inconsistent number of eligible targets")
    return counts.to_frame().join(eligible.groupby(["split", "model"])[METRICS].mean()).reset_index()
