"""Read and fit the two archived artificial coiled-coil assay libraries."""

from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.feature_extraction import DictVectorizer
from sklearn.linear_model import LinearRegression, Ridge


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CORE = (2, 9, 16, 23)
VARIABLE = sorted(i + offset for i in CORE for offset in (-1, 0, 4))


def face(sequence):
    return "".join(sequence[i] for i in VARIABLE)


def is_4h(sequence):
    return len(sequence) == 29 and all(
        sequence[i] in "IN" and sequence[i + 3] == "L"
        and sequence[i - 1] in "EK" and sequence[i + 4] in "EK" for i in CORE
    )


def add_scores(frame, name):
    score_file = DATA / f"{name}_scores.csv"
    if score_file.exists():
        extra = pd.read_csv(score_file)
        keys = ["sequence_x", "sequence_y"]
        columns = [c for c in ("icipa_score", "bcipa_score", "potapov_score") if c in extra]
        frame = frame.drop(columns=columns, errors="ignore")
        frame = frame.merge(extra[keys + columns].drop_duplicates(), how="left", on=keys,
                            validate="many_to_one")
    return frame


def read_library(name, scores):
    data = pd.read_csv(DATA / f"{name}_pairs.csv")
    required = ["protein_x", "protein_y", "sequence_x", "sequence_y", "interaction_score"]
    data["interaction_score"] = pd.to_numeric(data["interaction_score"], errors="coerce")
    data = data.loc[np.isfinite(data.interaction_score)]
    data = data.dropna(subset=required).copy()
    for side in ("x", "y"):
        data = data.loc[data[f"protein_{side}"].str.match(r"^4H\d+-")]
        data = data.loc[data[f"sequence_{side}"].map(is_4h)]
    if scores:
        data = add_scores(data, name)
    # Pool both reporter orientations and any aliases at the sequence-pair level.
    data[["left", "right"]] = np.sort(data[["sequence_x", "sequence_y"]].to_numpy(), axis=1)
    values = ["interaction_score"]
    if scores:
        values.extend(c for c in ("icipa_score", "bcipa_score", "potapov_score")
                      if c in data and data[c].notna().all())
        if "icipa_score" not in values:
            raise ValueError(f"Missing iCipa scores for {name}")
    return data.groupby(["left", "right"], as_index=False)[values].median()


def distinct_chains(frame):
    return set(frame["left"]) | set(frame["right"])


def split_libraries(scores):
    train, external = (read_library(name, scores) for name in ("ccng1", "ccmax"))
    seen = distinct_chains(train)
    seen_faces = {face(sequence) for sequence in seen}
    known = seen | distinct_chains(external)
    train = train.loc[train.left != train.right].reset_index(drop=True)
    external = external.loc[external.left != external.right].reset_index(drop=True)
    cold = external.loc[~external.left.isin(seen) & ~external.right.isin(seen)].reset_index(drop=True)
    cold["both_faces_new"] = ~(cold.left.map(face).isin(seen_faces)
                               | cold.right.map(face).isin(seen_faces))
    if not cold.both_faces_new.any():
        raise ValueError("The cold-start cohort is empty")
    if set(zip(train.left, train.right)) & set(zip(cold.left, cold.right)):
        raise ValueError("Unordered pair overlap across libraries")
    return train, cold, known


def features(first, second):
    position, neighbors = Counter(), Counter()
    states = []
    for h, i in enumerate(CORE):
        core = "".join(sorted([first[i], second[i]]))
        salts = sorted(["".join(sorted([first[i - 1], second[i + 4]])),
                        "".join(sorted([second[i - 1], first[i + 4]]))])
        position[f"h{h}-core-{core}"] += 1
        for salt in salts:
            position[f"h{h}-salt-{salt}"] += 1
        states.append((core, salts.count("EK")))
    # Adjacent positions share parameters but retain N-to-C order.
    for (c1, salt1), (c2, salt2) in zip(states, states[1:]):
        neighbors[f"adj-core-{c1}-{c2}"] += 1
        neighbors[f"adj-salt-{salt1}-{salt2}"] += 1
        neighbors[f"adj-cross-{c1}-{salt2}"] += 1
        neighbors[f"adj-cross-rev-{salt1}-{c2}"] += 1
    return position, neighbors


def fit_and_score(train, query):
    baseline = "icipa_score"
    calibrator = LinearRegression().fit(train[[baseline]], train.interaction_score)
    if calibrator.coef_[0] <= 0:
        raise ValueError("Expected a positive iCipa calibration slope. Check score sign and units.")
    reference = calibrator.predict(query[[baseline]])
    residual = train.interaction_score.to_numpy() - calibrator.predict(train[[baseline]])
    pairs = pd.concat([train, query], ignore_index=True)
    feature_pairs = [features(a, b) for a, b in zip(pairs.left, pairs.right)]
    predictions = {"iCipa": query[baseline].to_numpy()}
    for field, label in (("bcipa_score", "bCipa"), ("potapov_score", "Potapov")):
        if field in query and query[field].notna().all():
            predictions[label] = query[field].to_numpy()
    for name, layers in (("iCipa+position", (0,)), ("iCipa+adjacent", (1,)),
                         ("iCipa+both", (0, 1))):
        vectors = [dict(item[layers[0]]) if len(layers) == 1 else dict(item[0] + item[1])
                   for item in feature_pairs]
        encoder = DictVectorizer()
        x_train = encoder.fit_transform(vectors[:len(train)])
        model = Ridge(alpha=20.0, solver="lsqr", tol=1e-8).fit(x_train, residual)
        predictions[name] = reference + model.predict(encoder.transform(vectors[len(train):]))
    return pd.DataFrame(predictions), float(calibrator.coef_[0])
