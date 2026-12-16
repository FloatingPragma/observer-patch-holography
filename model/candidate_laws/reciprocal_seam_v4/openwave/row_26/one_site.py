"""A single-site directional ratio and its label-only control."""

import json
from pathlib import Path

import numpy as np

from . import pair_rim as pair

OUT = Path(__file__).with_suffix(".json")
N = pair.N
M = 17 / 32
J = np.arange(347, 380)
LABELS = pair.sky.DATES[J]
AXIS = np.array([2, -3, 6]) / 7
SIDE = np.array([3, 2, 0]) / np.sqrt(13)


def observation(d, shift, mode):
    """Only the delay generator receives d. Integrate over the observed sky."""
    if mode == "labels":
        p = None
        score = LABELS.copy()
    else:
        p, b = pair.sky.signs(shift / N)
        score = LABELS * b[J]
    if mode == "unpaired":
        score *= 0
    edges = np.clip((pair.sky.EDGES[J[0] : J[-1] + 2] - M) / d, -1, 1)
    weights = np.diff(edges) / 2
    longitudinal = np.diff(edges**2) / 4
    transverse = (weights - np.diff(edges**3) / 6) / 2
    eps = 0.25 if mode == "biased" else 0
    normalization = 1 + eps
    first = AXIS * (longitudinal @ score) + eps * SIDE * (transverse @ score)
    return dict(
        blank=None if p is None else float(p),
        mean=float(weights @ score / normalization),
        delay=float(weights @ ((M - LABELS) * score) / normalization),
        direction=(first / normalization).tolist(),
    )


def read(raw):
    if not raw["delay"]:
        return None
    return -np.asarray(raw["direction"]) / raw["delay"]


def trial(d, shift, mode):
    obs = observation(d, shift, mode)
    k = read(obs)
    score = None
    if k is not None and mode == "pulse":
        u = 4 * N**2 * obs["mean"] / obs["blank"] ** 2
        score = (pair.source(0)["E"] * u * k).tolist()
    return dict(
        distance=d,
        shift=shift,
        mode=mode,
        records=obs,
        inverse_vector=k.tolist() if k is not None else None,
        pair_vector=score,
    )


def hidden(d, shift, gains=(1, 1)):
    """No stop label reaches the decoder. Integrate all bins, including misses."""
    _, b = pair.sky.signs(shift / N)
    result = []
    for m, g in zip(pair.sky.EPOCHS, gains, strict=True):
        edges = np.clip((pair.sky.EDGES - m) / d, -1, 1)
        scalar = g * np.diff(edges) @ b / 2
        vector = g * AXIS * (np.diff(edges**2) @ b / 4)
        result.append(dict(m=m, mean=float(scalar), vector=vector.tolist()))
    return result


def two_dates(first, last):
    def ratio(item):
        return np.asarray(item["vector"]) / item["mean"]

    return (ratio(first) - ratio(last)) / (last["m"] - first["m"])


def report():
    return dict(
        scope="One stop per sign pair, delay controller supplies the chart. Label-only comparisons use no pulse or blank calibration.",
        m=M,
        guard=[347, 379],
        axis=AXIS.tolist(),
        blind=[hidden(d, shift) for d, shift in [(1 / 16, 0), (1 / 8, 0), (1 / 8, 6)]],
        trials=[
            trial(d, shift, mode)
            for d, shift in [(1 / 16, 0), (1 / 8, 0), (1 / 8, 6)]
            for mode in ["pulse", "labels", "unpaired", "biased"]
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
