"""Interval proof from first times alone. No directional pilots are used."""

import json
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import ceil, exp

import numpy as np

from . import contrast_bounds as box
from . import signal_counts as counts
from . import signal_reader as sr
from .registration import digest

SEED = 202612162
N = counts.TRIALS
NAMES = [f"{i}.{n}" for i in range(9) for n in (3, 7)]
ENTRIES = list(combinations_with_replacement(range(len(NAMES)), 2))
SLOTS = tuple(range(6))


def argument(x):
    """Cosh on [0,5] by exact Taylor bounds with geometric remainder."""
    assert 0 <= x <= 5
    total = term = F(1)
    for k in range(2, 34, 2):
        term *= x * x / (k * (k - 1))
        total += term
    assert term >= 0
    return box.Bounds(total, total + term / 32)


def distance(z):
    """Outward bounds. Values below one give a zero lower endpoint."""
    unit = 10000

    def search(target, upper):
        lo, hi = 0, 5 * unit
        assert z.hi >= 1 and argument(F(5)).lo > target
        while hi - lo > 1:
            k = (lo + hi) // 2
            guess = argument(F(k, unit))
            if (guess.lo if upper else guess.hi) < target:
                lo = k
            else:
                hi = k
        return hi if upper else lo

    return [search(z.lo, False) / unit, search(z.hi, True) / unit]


def rank_certificate(other, ids):
    # If some M + D in this interval box killed a nonzero x, then
    # |x| <= |M^{-1}| E |x|. Check a strict bound in a weighted norm.
    values = [other[i, j] for i in ids for j in ids]
    m = np.array([(a.lo + a.hi) / 2 for a in values], dtype=object).reshape(4, 4)
    e = np.array([(a.hi - a.lo) / 2 for a in values], dtype=object).reshape(4, 4)
    inv = counts.cb.inverse(m)
    assert np.array_equal(inv @ m, np.eye(4))
    test = abs(inv) @ e
    weight = test.sum(axis=1)
    assert min(weight) > 0
    bound = max((test @ weight) / weight)
    return {
        "labels": [NAMES[i] for i in ids],
        "weighted_norm_upper": ceil(bound * 10**6) / 10**6,
        "all_invertible_certified": bool(bound < 1),
    }


def infer(cal, records, end):
    coeff = counts.solve(cal, end, SLOTS)
    other = {}
    for ij, row in zip(ENTRIES, sr.local(records, end), strict=True):
        z = counts.estimate(coeff, row, N, SLOTS, signed_only=True)
        assert z.lo > 0
        other[ij] = other[ij[::-1]] = z

    def pairing(i, j):
        if i == j:
            return box.ONE
        return other[i, j] / (other[i, i] * other[j, j]).root()

    def frame(indices):
        o, *axes = indices
        # Subtraction before normalization avoids reusing noisy diagonal
        # ratios in the Gram product. This form uses only the first times.
        g = [
            [
                ((other[o, i] * other[o, j]) / other[o, o] - other[i, j])
                / (other[i, i] * other[j, j]).root()
                for i in axes
            ]
            for j in axes
        ]
        volume = box.det_box([[box.ZERO] * 3, *g])
        return {"labels": [NAMES[i] for i in indices], "determinant": volume.report()}

    steps = [distance(pairing(i, i + 1)) for i in range(0, len(NAMES), 2)]
    return {
        "one_stop": rank_certificate(other, [5, 13, 15, 17]),
        "mixed": rank_certificate(other, [5, 12, 14, 17]),
        "initial": frame([0, 8, 10, 12]),
        "final": frame([1, 3, 5, 7]),
        "steps": steps,
        "speeds_per_write": [[x / 4 for x in row] for row in steps],
        "initial_to_last": distance(pairing(0, len(NAMES) - 1)),
        "unresolved": [
            [NAMES[i], NAMES[j]] for i, j in ENTRIES if i != j and pairing(i, j).lo <= 1
        ],
    }


def run():
    meta, cal, (early,) = sr.load()
    tags = meta["panels"][0]
    panels = [tags.index(t) for t in NAMES]
    rng = np.random.default_rng(SEED)
    records = np.stack(
        [counts.sample(early[0, panels[i], panels[j]], N, rng) for i, j in ENTRIES]
    )
    return {
        "manifest_sha256": meta["manifest_sha256"],
        "source_sha256": digest(sr.SOURCE),
        "seed": SEED,
        "trials_per_pair": N,
        "risk": 2 * len(ENTRIES) * 2 * len(SLOTS) * exp(-32),
        "names": NAMES,
        "pairs": "upper triangle with diagonal in row order",
        "clocks": [infer(cal, records, end) for end in (0, 1)],
        "counts": records.tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
