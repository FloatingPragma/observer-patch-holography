"""Check the signed timing and an explicit two-upper flight."""

from itertools import combinations
import json
from math import atan2, asin, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ...runner import check
from . import cluster_flight as c

DOC = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_timing():
    check(c.read(), DOC)
    for row in DOC["trials"]:
        n = row["n"]
        assert n < row["flight"] < n + 1
        for d, name in ((1, "right"), (-1, "left")):
            left, centre, right = np.transpose(row[name]["frequencies"]) / c.UNIT
            a = 2 * centre - left - right
            b = d * (right - left)
            assert min(b[1:]) > 1.17e-6 and a[2] > 3.17e-7 and a[3] < -8.56e-7
            assert a[0] > 6.19e-6
            angle = atan2(b[1], a[1])
            assert abs(pi / 2 / angle - row["flight"]) < 2e-5
            assert abs(sin(c.Q / 2) / sin(angle / 4) - sqrt(n * n + 1)) < 2e-5
            for i, m in enumerate(row["stops"]):
                assert abs((a[i] + 1j * b[i]) / a[0] - np.exp(1j * m * angle)) < 2e-6
    assert 9 * asin(sqrt(20) * 1.01e-9 / 6.19e-6) < 0.0066


def test_all_local_equations():
    # Exhaust every predecessor in one sweep on the n+4 central window.
    for n in range(1, 9):
        words = list(combinations(range(n + 4), n))
        i = words.index(tuple(range(2, n + 2)))
        for t in (*c.arms(n, 1), *c.arms(n, -1)):
            f = c.factors(n, t)
            y = np.array(
                [np.prod(f[np.array(w) + c.GUARD - 2, np.arange(n)]) for w in words]
            )
            z = np.array([c.inertia.study.amplitude(w, t) for w in words])
            np.testing.assert_allclose(y, z / z[i], atol=2e-11, rtol=0)
            out = c.inertia.sweep(y.copy(), words, n + 4)
            assert abs(out[i] - c.inertia.study.phases(n, t)[2]) < 1e-12


def test_pair_finite_arrivals():
    # Propagate both finite launches directly, also erasing the arm at launch.
    n = 2
    width = n + 2 * c.GUARD
    words = list(combinations(range(width), n))
    indices = [words.index((x, x + 1)) for x in range(c.GUARD - 2, c.GUARD + 3, 2)]
    for d, key in ((1, "right"), (-1, "left")):
        z = np.array(
            [[c.inertia.study.amplitude(w, t) for t in c.arms(n, d)] for w in words]
        )
        z /= z[indices[1]].copy()
        norm = np.linalg.norm(z.sum(1)) ** 2
        dnorm = np.linalg.norm(z) ** 2
        panel = DOC["trials"][1][key]
        for y in panel["frequencies"]:
            assert (
                np.max(abs(abs(z[indices].sum(1)) ** 2 / norm - np.array(y) / c.UNIT))
                < 1e-12
            )
            assert (
                np.max(
                    abs(
                        (abs(z[indices]) ** 2).sum(1) / dnorm - panel["erased"] / c.UNIT
                    )
                )
                < 1e-12
            )
            c.inertia.sweep(z, words, width)
