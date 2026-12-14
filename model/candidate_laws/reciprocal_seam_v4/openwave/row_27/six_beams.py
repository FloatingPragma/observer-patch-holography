"""Compare measurements on six holders with one regular optical ray."""

from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
from pathlib import Path

import numpy as np
from ..row_26 import six_radii as s

OUT = Path(__file__).with_suffix(".json")
UNIT = s.UNIT
QUADS = tuple(combinations(range(6), 4))
CORE = (0, 2, 3, 5)
STEP = 1 / 128


def mean_slopes():
    """64 times the symmetrized fractional contrast on unit sign changes."""
    q = s.signal_grid()
    b, *arms = [x for _, x in s.launches()]
    basis = (np.array(arms[:3]) - b) * np.array([12, 12, 6])[:, None, None]
    v = np.einsum("ijab,kba->ijk", q, basis).real
    dist = abs(np.subtract.outer(np.arange(6), np.arange(6)))
    raw = (2**dist)[:, :, None] * v
    coeff = 32 * (raw + raw.swapaxes(0, 1))
    assert abs(coeff - np.rint(coeff)).max() < 1e-12
    return raw, np.rint(coeff).astype(int)


def residuals(coeff):
    terms = []
    for i, j, k, last in QUADS:
        x = (j - i) * (last - k) * (coeff[i, j] + coeff[k, last])
        y = (last - i) * (k - j) * (coeff[i, last] + coeff[j, k])
        z = (k - i) * (last - j) * (coeff[i, k] + coeff[j, last])
        terms.append(x + y - z)
    return np.array(terms)


def bounds(tables, epsilon):
    """Lower bounds on both terms' changes after reference calibration."""
    base, trial = tables
    lo = (trial - 3 * epsilon) / (base + 3 * epsilon)
    hi = (trial + 3 * epsilon) / (base - 3 * epsilon)
    assert lo.min() > 0
    i, j, k, last = CORE

    def pair(table, x, y):
        return sqrt(table[x, y] * table[y, x])

    den = pair(lo, i, k) * pair(lo, j, last)
    return [
        sqrt(den / (pair(hi, u, v) * pair(hi, w, z)))
        for u, v, w, z in [(i, j, k, last), (i, last, j, k)]
    ]


def read():
    slopes, coeff = mean_slopes()
    raw = json.loads(s.OUT.read_bytes())
    d = abs(np.subtract.outer(np.arange(6), np.arange(6)))
    C = 2.0 ** (-d)
    trial = C * (1 + STEP * slopes[:, :, 2] / 6)
    error = 1e-6
    return dict(
        chart=raw["chart"],
        source_sha256=sha256(s.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        scale64=coeff.tolist(),
        quadruples=[list(row) for row in QUADS],
        residuals=residuals(coeff).tolist(),
        core=list(CORE),
        step=STEP,
        tag_hit=s.pack(1 / 3 + 2 * np.array([C, trial]) / 3),
        blank=s.pack(1 / 3),
        power_half=s.pack(bounds([C, trial], 0.0)),
        error=error,
        lower=s.pack(bounds([C, trial], error)),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
