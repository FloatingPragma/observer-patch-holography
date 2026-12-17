"""Six calibrated scalar transmissions in either orientation.

Only the terminal counts enter the distance matrix. The earlier, frozen
unresolved-pulse predictions enter solely to forecast the moving readout.
"""

import json
from itertools import combinations
from math import exp

import numpy as np

from .registration import HERE, digest

STATIONS = "GDHI"
RAW = HERE / "spoke_signals.json"
PULSES = HERE / "loop_forecast.json"
PREDICTION = HERE / "spoke_forecast.json"
PANELS = ("forward", "reverse")
EPSILON = 2e-5
RANGE_ERROR = 0.00121
MOVING_ERROR = 0.00061
SHOTS = 2**38


def means(hits):
    return 2 * np.asarray(hits) / SHOTS - 1


def measurements():
    data = json.loads(RAW.read_bytes())
    assert data["registration_sha256"] == digest(HERE / "ruler_source.json")
    assert data["attempts_per_question"] == SHOTS
    signs = data["reference_and_mixed"]
    result = {}
    for label in PANELS:
        d = np.zeros((4, 4))
        for i, j in combinations(range(4), 2):
            link = STATIONS[i] + STATIONS[j]
            ref, question = means(signs[link if label == "forward" else link[::-1]])
            assert ref > 0.1249 and 7.5 * EPSILON / ref < RANGE_ERROR
            d[i, j] = d[j, i] = 2.25 - 3.75 * question / ref
        result[label] = d
    return result


def gram(d, root=0):
    cols = [j for j in range(4) if j != root]
    x = d[cols, root]
    return (x[:, None] + x[None, :] - d[np.ix_(cols, cols)]) / 2


def frame(d, order):
    """Choose an origin and any three successive basis sightings."""
    keys = [STATIONS.index(k) for k in order]
    x = np.zeros((4, 3))
    x[keys[1:]] = np.linalg.cholesky(gram(d[np.ix_(keys, keys)]))
    return x


def fold(d, i, j):
    """Planar completion when ij is omitted. Mirror either tip if desired."""
    a, b = [r for r in range(4) if r not in (i, j)]
    x = np.zeros((4, 2))
    x[b, 0] = np.sqrt(d[a, b])
    for s in [i, j]:
        x[s, 0] = (d[a, s] + d[a, b] - d[b, s]) / (2 * x[b, 0])
        x[s, 1] = np.sqrt(d[a, s] - x[s, 0] ** 2)
    x[j, 1] *= -1
    return x


def fit(d):
    least = np.linalg.eigvalsh(gram(d))[0]
    assert least > 0.105
    # Each diagonal changes by at most eps and each cross term by 1.5 eps.
    assert 4 * RANGE_ERROR < least
    gaps = {}
    for i, j in combinations(range(4), 2):
        x = fold(d, i, j)
        distance = ((x[:, None] - x[None, :]) ** 2).sum(axis=-1)
        diff = abs(distance - d)
        assert diff[i, j] > 0.01
        gaps[STATIONS[i] + STATIONS[j]] = float(diff[i, j])
        diff[i, j] = diff[j, i] = 0
        assert diff.max() < 1e-12
    return {
        "squared": d.tolist(),
        "smallest_gram_eigenvalue": float(least),
        "missing_pair_squared_difference": gaps,
    }


def freeze():
    # The centre is also recorded on the later trial. It is withheld
    # from the inversion on the three outer stations.
    data = json.loads(RAW.read_bytes())
    pulse = json.loads(PULSES.read_bytes())
    assert pulse["manifest_sha256"] == data["manifest_sha256"]
    assert pulse["stops"][3:7] == [3, 4, 5, 6]
    idx = [pulse["names"].index(s) for s in STATIONS]
    forecasts = {}
    for (label, d), listener in zip(measurements().items(), "HK", strict=True):
        prior = (
            np.asarray(pulse["predictions"][listener]["sites"][0][3:7])[:, idx]
            / pulse["scale"]
        )
        forecasts[label] = {
            **fit(d),
            "pulse_listener": listener,
            "unlabelled_means": np.round(prior @ d, 7).tolist(),
        }
    return {
        "manifest_sha256": data["manifest_sha256"],
        "transmission_sha256": digest(RAW),
        "previous_forecast_sha256": digest(PULSES),
        "order": STATIONS,
        "stops": [3, 4, 5, 6],
        "predictions": forecasts,
        "simultaneous_risk": 2
        * (24 + 12 + 32)
        * exp(-SHOTS * (EPSILON - 1e-10) ** 2 / 2),
    }


if __name__ == "__main__":
    print(json.dumps(freeze(), indent=1))
