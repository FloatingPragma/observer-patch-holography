"""Train on the two pilot stations. Score the two other stations blind."""

import json
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PAIRS = list(combinations_with_replacement(range(4), 2))
IDEAL = np.array([[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 2, 0], [0, 0, 0, 2]])


def decode(gains, phases, clock):
    directions = np.array([[1, 0], [0, 1], [-1, 1], [-1, 0], [0, -1], [1, -1]])
    inverse = np.linalg.inv(directions.T @ np.diag(gains) @ directions / 2)
    speed = 1 / np.sqrt(inverse[0, 0])
    frame = np.linalg.cholesky(inverse) * speed
    c, s = np.moveaxis(np.asarray(phases), -1, 0)
    x, k = np.linalg.solve(frame, np.arctan2(s, c).T)
    a, b, d = np.asarray(clock).T
    e = np.arccos((a + d) / (2 * b)) / speed
    return x, k, e


def survey(data, second):
    stations = data["stations"]
    key = "held_123" if second else "pilot_012"
    arms = [
        decode(stations[i + 2 * int(second)]["gains"], a["phase_pairs"], a[key])
        for i, a in enumerate(data["arms"])
    ]
    (x, k, e), (y, l, f) = arms
    return np.column_stack((x, y, k, l)), e + f, np.column_stack((x + e, y + f))


def fit(p, t):
    design = np.column_stack(
        [p[:, i] * p[:, j] * (1 if i == j else 2) for i, j in PAIRS]
    )
    coeff, _, rank, svals = np.linalg.lstsq(design, t * t, rcond=None)
    if rank != 10:
        raise ValueError("Dependent pilots")
    m = np.zeros((4, 4))
    for (i, j), z in zip(PAIRS, coeff, strict=True):
        m[i, j] = m[j, i] = z
    return m, svals


def score(p, t, m, scale):
    x, y, k, l = p.T
    pred = {
        "learned": np.sqrt(np.sum((p @ m) * p, axis=1)),
        "three": np.sqrt((x + y) ** 2 + (k + l) ** 2 + (k - l) ** 2),
        "drop_difference": np.hypot(x + y, k + l),
        "surfaces": np.hypot(x, k) + np.hypot(y, l),
        "use_pilot_setting": scale + (k * k + l * l) / (2 * scale),
    }
    return {key: float(np.max(np.abs(z / t - 1))) for key, z in pred.items()}


def receipt():
    data = json.loads((HERE / "pulses.json").read_bytes())
    p, t, q = survey(data, False)
    v, w, _ = survey(data, True)
    scales = np.array([a for a, _ in data["menu"]])
    roles = np.array([a for _, a in data["menu"]])
    results = []
    for s in sorted(set(scales), reverse=True):
        train = (scales == s) & (roles == "fit")
        m, svals = fit(p[train] / s, t[train] / s)
        locked = (scales == s) & (roles != "detuned")
        results.append(
            {
                "q": float(s),
                "pilot_error": float(np.max(abs(q[locked] - s))),
                "min_singular": float(svals[-1]),
                "matrix": m.tolist(),
                "spectrum": np.linalg.eigvalsh(m).tolist(),
                "norm_error": float(np.linalg.norm(m - IDEAL)),
                "worst_relative_error": {
                    name: score(v[ix], w[ix], m, s)
                    for name in ["held", "detuned"]
                    if np.any(ix := (scales == s) & (roles == name))
                },
            }
        )
    return results


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2, allow_nan=False))
