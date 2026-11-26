"""Residual kernel benchmark for archived artificial four-heptad tag pairs."""

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.spatial.distance import pdist, squareform
from sklearn.linear_model import LinearRegression

from coil_pilot import face, fit_and_score, is_4h


BLOCK_SIZE = 128
RIDGE_ALPHA = 1.0


def _pair_kernel(
    similarity: np.ndarray, first: np.ndarray, second: np.ndarray
) -> np.ndarray:
    a, b = first.T
    c, d = second.T
    direct = similarity[np.ix_(a, c)] * similarity[np.ix_(b, d)]
    swapped = similarity[np.ix_(a, d)] * similarity[np.ix_(b, c)]
    first_norm = np.sqrt(1.0 + similarity[a, b] ** 2)
    second_norm = np.sqrt(1.0 + similarity[c, d] ** 2)
    return (direct + swapped) / np.outer(first_norm, second_norm)


def pair_kernel_scores(
    train: pd.DataFrame, query: pd.DataFrame
) -> tuple[pd.DataFrame, dict[str, int | float]]:
    """Fit two residual columns on the same unordered interface-pair prototypes."""
    train = train[["left", "right", "icipa_score", "interaction_score"]]
    query = query[["left", "right", "icipa_score"]]
    inputs = pd.concat([train.drop(columns="interaction_score"), query], ignore_index=True)
    sequences = set(inputs.left) | set(inputs.right)
    if any(not isinstance(sequence, str) or not is_4h(sequence) for sequence in sequences):
        raise ValueError("The benchmark requires artificial four-heptad tag sequences")

    train_faces = sorted({face(sequence) for sequence in set(train.left) | set(train.right)})
    if len(train_faces) < 2:
        raise ValueError("Two distinct training fingerprints are required to set bandwidth")
    all_faces = train_faces + sorted({face(sequence) for sequence in sequences} - set(train_faces))
    face_ids = {fingerprint: index for index, fingerprint in enumerate(all_faces)}
    sequence_ids = {sequence: face_ids[face(sequence)] for sequence in sequences}
    pairs = np.sort(inputs[["left", "right"]].apply(lambda column: column.map(sequence_ids)), axis=1)
    prototypes, inverse = np.unique(pairs[:len(train)], axis=0, return_inverse=True)
    inverse = inverse.reshape(-1)

    fingerprints = np.asarray([list(fingerprint.encode("ascii")) for fingerprint in all_faces])
    face_length = fingerprints.shape[1]
    bandwidth = float(np.median(pdist(fingerprints[:len(train_faces)], "hamming") * face_length))
    distances = squareform(pdist(fingerprints, "hamming")) * face_length
    similarity = np.exp2(-distances / bandwidth)

    original, _ = fit_and_score(train, inputs)
    observed = train.interaction_score.to_numpy()
    calibrator = LinearRegression().fit(train[["icipa_score"]], observed)
    calibrated = calibrator.predict(inputs[["icipa_score"]])
    base = np.column_stack([calibrated, original["iCipa+position"].to_numpy()])
    residuals = observed[:, None] - base[:len(train)]
    prototype_residuals = np.zeros((len(prototypes), residuals.shape[1]))
    np.add.at(prototype_residuals, inverse, residuals)
    prototype_residuals /= np.bincount(inverse)[:, None]
    means = prototype_residuals.mean(axis=0)

    gram = np.empty((len(prototypes), len(prototypes)), order="F")
    for start in range(0, len(prototypes), BLOCK_SIZE):
        stop = start + BLOCK_SIZE
        gram[start:stop] = _pair_kernel(similarity, prototypes[start:stop], prototypes)
    diagonal = np.diag(gram).copy()
    kernel_min, kernel_max = float(gram.min()), float(gram.max())
    tolerance = 1e-12
    if (not np.allclose(diagonal, 1.0, atol=tolerance, rtol=0)
            or not 0.0 <= kernel_min <= kernel_max <= 1.0 + tolerance):
        raise ValueError("Expected a normalized pair kernel with entries in [0, 1]")
    gram.flat[::len(prototypes) + 1] += RIDGE_ALPHA
    factor = cho_factor(gram, lower=True, overwrite_a=True)
    coefficients = cho_solve(factor, prototype_residuals - means)

    query_pairs = pairs[len(train):]
    corrected = base[len(train):].copy()
    for start in range(0, len(query_pairs), BLOCK_SIZE):
        stop = start + BLOCK_SIZE
        block = _pair_kernel(similarity, query_pairs[start:stop], prototypes)
        corrected[start:stop] += block @ coefficients + means

    scores = original.iloc[len(train):][["iCipa", "iCipa+position"]].reset_index(drop=True)
    scores = scores.rename(columns={"iCipa+position": "A"})
    scores[["iCipa+pair_kernel", "A+pair_kernel"]] = corrected
    if not np.isfinite(scores.to_numpy()).all():
        raise ValueError("A nonfinite prediction prevents ranking the archived pairs")
    diagnostics = {
        "train_raw_rows": len(train),
        "train_fingerprints": len(train_faces),
        "train_prototypes": len(prototypes),
        "bandwidth": bandwidth,
        "ridge_alpha": RIDGE_ALPHA,
        "kernel_diagonal_min": float(diagonal.min()),
        "kernel_diagonal_max": float(diagonal.max()),
        "kernel_min": kernel_min,
        "kernel_max": kernel_max,
    }
    return scores, diagnostics
