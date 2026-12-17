"""Two readers predict a third visibility from sampled counts.

The selected stops use the chart and target time only. Linear programming on
the real calibration rows selected a sparse set by minimizing the sum of the
absolute coefficients on stops 1..512. Keep this support fixed and solve the
square problem again in every replay. No optimality claim is needed.
"""

import json
from pathlib import Path

import numpy as np

from .history import H

HERE = Path(__file__).resolve().parent
SCHEDULE = {
    4: [147, 150, 255, 262, 384, 387, 391],
    19: [
        31,
        35,
        38,
        115,
        164,
        181,
        184,
        231,
        241,
        255,
        269,
        314,
        317,
        334,
        337,
        426,
        429,
        433,
        457,
    ],
}
HELD = (38, 32)


def design(chart):
    a = np.array(chart["corners"]) / 6
    left, right = np.array(chart["faces"]).T
    k = (np.eye(len(a))[left] - np.eye(len(a))[right]) / np.sqrt(a)
    w, u = np.linalg.eigh(k.T @ k)
    phi = 2 * np.arcsin(H * np.sqrt(w[1:]) / 2)
    b2 = (k @ u[:, 1:]) ** 2

    def row(index, stop):
        return b2[index] * (1 - np.cos(stop * phi))

    keys = [(s, n) for s, ns in SCHEDULE.items() for n in ns]
    matrix = np.array([row(*key) for key in keys]).T
    target = row(*HELD)
    weights = np.linalg.solve(matrix, target)
    assert max(abs(matrix @ weights - target)) < 1e-11
    # Use the same number of preparations per axis at each stop.
    counts = np.ceil(400_000 + 80_000_000 * abs(weights) / sum(abs(weights))).astype(
        int
    )
    return keys, weights, counts


def interval(weights, counts, hits, alpha):
    """Bound log visibility by concentration of the linear term and a Hessian bound.

    For log|x| the Hessian has operator norm |x|^-2. Union-bound the two
    axes at each stop to bound the Taylor remainder. The gradient of the
    linear term uses the true, fixed probabilities, even though the lower
    bound on their length is inferred from the sample.
    """
    xy = 2 * np.asarray(hits) / counts[:, None] - 1
    vis = np.linalg.norm(xy, axis=1)
    err2 = 4 * np.log(8 * len(counts) / alpha) / counts
    lower = vis - np.sqrt(err2)
    if min(lower) <= 0:
        return {"estimate": None, "lower": 0.0, "upper": 1.0}
    logv = weights @ np.log(vis)
    linear = np.sqrt(2 * np.log(4 / alpha) * np.sum(weights**2 / (counts * lower**2)))
    remainder = np.sum(abs(weights) * err2 / (2 * lower**2))
    radius = linear + remainder
    return {
        "estimate": np.exp(logv),
        "lower": np.exp(logv - radius),
        "upper": min(1.0, np.exp(logv + radius)),
        "linear": linear,
        "remainder": remainder,
    }


def trial(chart, observations):
    keys, weights, counts = design(chart)
    result = {
        "seed": 3407,
        "held": list(HELD),
        "stops": [list(k) for k in keys],
        "shots_per_axis": counts.tolist(),
        "shots_per_preparation": int(2 * sum(counts)),
        "family_confidence": 0.99,
        "l1": float(sum(abs(weights))),
    }
    rng = np.random.default_rng(result["seed"])
    for prep in ("vacuum", "calibration"):
        source = np.array([observations[prep][str(s)][n] for s, n in keys])
        hits = rng.binomial(counts[:, None], source)
        prediction = interval(weights, counts, hits, 0.005)
        # Only here read the third receiver's exact pair probabilities.
        s, n = HELD
        truth = np.linalg.norm(2 * np.array(observations[prep][str(s)][n]) - 1)
        result[prep] = {
            "hits": hits.tolist(),
            "prediction": prediction,
            "held_visibility": truth,
        }
    return result


if __name__ == "__main__":
    history = json.loads((HERE / "history.json").read_bytes())
    data = json.loads((HERE / "probabilities.json").read_bytes())
    print(json.dumps(trial(history["experiment"], data), indent=2))
