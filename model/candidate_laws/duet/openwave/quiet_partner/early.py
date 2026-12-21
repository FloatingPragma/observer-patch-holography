"""Use ages 1 and 2 alone for the mixed setting-0 input. No late fit."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

from model.candidate_laws.duet.receipts import same
from . import mixed

OUT = Path(__file__).with_suffix(".json")


def reconstruct(c, b1, b2, a1, u1, u2):
    g = b1 / b2 - 1
    h = c * b2 / b1**2 - 1
    p = (a1 - b1) / (1 - b1 / c)
    a, b, e = h + 2 * g, 2 * h * g + g * g, h * g * g
    m0, m1 = u2, (u1 - u2) / g
    assert 0 < m1 < 2 * m0

    def residual(x):
        # Recurrence of the three spectral moments. Eliminate moments
        # two through four using the independently measured baseline.
        k = (x - 5) * m1 + 2 * (1 - x) * m0
        m2 = (c - m0 - a * m1 - e * k) / (b + 4 * e)
        m3 = 4 * m2 + k
        m4 = 4 * m3 - (5 - x) * m2 + 2 * (1 - x) * m1
        assert 0 < m2 < 2 * m1
        return m1 + a * m2 + b * m3 + e * m4 - 2 * c + p[0]

    assert residual(0) > 0 > residual(1)
    x = brentq(residual, 0.0, 1.0)
    y = x / (1 - p.mean() / c)
    assert 0 < y < 1
    lam = np.array([1 - np.sqrt(x), 1 + np.sqrt(x), 2.0])

    def response(n):
        return (1 + g * lam) ** (-n) / (1 + h * lam)

    ones = np.ones(3)
    w0 = np.linalg.solve(np.stack([ones, lam, response(1)]), [c, 2 * c - p[0], u1])
    diff = np.linalg.solve(np.stack([ones, lam, lam**2]), [0, -1, y - 3])
    w1 = w0 + (p[1] - p[0]) * diff
    assert np.min([w0, w1]) > 0
    np.testing.assert_allclose(w0 @ response(2), u2, rtol=0, atol=1e-10)
    return x, {str(n): (1 + w1 @ response(n)) / 2 for n in mixed.TEST}


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cell = mixed.native()
    args = [
        cell(0, 0, 1)[0],
        cell(0, 1, 1)[0],
        cell(0, 1, 2)[0],
        cell(1, 0, 1),
        cell(1, 1, 1)[0],
        cell(1, 1, 2)[0],
    ]
    x, estimates = reconstruct(*args)
    assert abs(x - 0.2) < 1e-7
    for n in mixed.TEST:
        assert abs(estimates[str(n)] - (1 + cell(1, 1, n)[1]) / 2) < 1e-7
    return dict(
        inputs=[a.tolist() for a in args],
        overlap_sq=round(float(x), 6),
        setting1={k: round(float(v), 6) for k, v in estimates.items()},
    )


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify())
