"""What a boundary reading could infer from the central Maxwell number record."""

import json
from collections import Counter
from hashlib import sha256
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import field_entropy as modes

OUT = Path(__file__).with_suffix(".json")
BANK = (
    Path(__file__).resolve().parents[3]
    / "reciprocal_seam/openwave/row_26/rim_capacity/receipt.json"
)
SHA = "beb6c37592b5415bc0687dc60079a8c80e4dd9734bb059f1d7fe7e261754c628"


def guard():
    body = BANK.read_bytes()
    assert sha256(body).hexdigest() == SHA
    archive = json.loads(body)
    counts = Counter()
    for word in archive["conditional_words"]:
        d = word["distinct_full_completions"]
        assert d == word["ordinary_weight"]
        counts[d] += d
    assert counts == {1: 2, 5: 30, 25: 100}
    mean = sum(log(d) * n for d, n in counts.items()) / 132
    variance = sum((log(d) - mean) ** 2 * n for d, n in counts.items()) / 132
    return variance, archive["manifests"]


def bins(split=1, order=12):
    """Use the registered strip bins or subdivide each with the same overflow convention."""
    lo, hi = np.array([(a, b) for a, b, _ in modes.edges()]).T
    width = (hi - lo) / split
    a = (lo[:, None] + width[:, None] * np.arange(split)).ravel()
    cap = 1 + np.ceil(24 / (2 * pi * a))
    x, w = leggauss(order)
    dx = np.repeat(width, split)[:, None] / 2
    f = a[:, None] + dx * (1 + x)
    weights = modes.h2(f) * w * dx
    mass = weights.sum(axis=1)
    mean = (weights / np.expm1(2 * pi * f)).sum(axis=1) / mass
    return mass, mean, cap


def local_score(count, mean, cap):
    """Derivative of the log probability with respect to the mean occupation."""
    return np.where(count == cap, cap, count - mean) / (mean * (1 + mean))


def coefficients(split=1, order=12):
    mass, mean, cap = bins(split, order)
    tail = np.exp(-cap * np.log1p(1 / mean))
    # Three axes, each excited on a third of the launches. Units per R^4.
    fisher = np.sum(mass**2 * (1 - tail) / (3 * mean * (1 + mean)))
    entropy = modes.entropy_weight(mean, cap) @ mass
    return float(entropy), float(fisher)


def receipt():
    var, manifests = guard()
    rows = []
    for split in (1, 2, 4, 8, 16):
        s, info = coefficients(split)
        rows.append(
            {
                "bins_per_electric_component": 192 * split,
                "number_entropy_slope_per_R4": round(s, 11),
                "information_per_R8": round(info, 11),
                "required_rms_nats_for_exact_number_balance": round(s / sqrt(info), 9),
                "single_guard_fraction_upper_numerical": round(sqrt(info * var) / s, 9),
            }
        )
    return {
        "scope": "effective plateau, right derivative in squared amplitude at zero, three electric axes",
        "conditional_readout": "fixed kernel from one joint capped number word, no preparation side channel",
        "six_owner_receipt_sha256": SHA,
        "manifests": manifests,
        "guard_variance_nats_squared": round(var, 12),
        "conformal_slope_per_R4": round(4 * pi**2 / 15, 11),
        "comparison": rows,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
