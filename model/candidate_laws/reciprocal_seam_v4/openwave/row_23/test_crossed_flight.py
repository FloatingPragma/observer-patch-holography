"""Path uniqueness and mixed-phase predictions independent of the full matrices."""

from collections import Counter
from itertools import product
import json
from math import asin, pi, sqrt

import numpy as np
import pytest

from . import crossed_flight as f


def test_front_paths_and_trapezoids():
    for s, n, j in f.PANELS:
        # Each label can wait or transfer. Even ignoring mutual exclusion,
        # there is just one joint front trajectory that can give the report.
        for start in (s, s + 2 * j):
            for initial in (start, start + 2 * n - 1):
                paths = Counter({initial: 1})
                for step in range(n):
                    nxt = paths.copy()
                    for x, count in paths.items():
                        other = x + (-1) ** (x + step)
                        if 0 <= other < 12:
                            nxt[other] += count
                    paths = nxt
                assert paths[start + n] == 1
        # At the end of each write compare the two possible positions.
        # No charge model enters the overlap count.
        overlap = np.zeros(11)
        for k in range(n):
            left, right = s + k, s + 2 * n - 1 - k
            overlap[left + 2 * j : right] += 1 if k == 0 else 2
        c = s + n + j - 1
        assert np.array_equal(
            overlap, np.maximum(0, 2 * (n - j) - 1 - 2 * abs(np.arange(11) - c))
        )


@pytest.fixture(scope="module")
def receipt():
    data = json.loads(f.OUT.read_text())
    replay = f.report()
    assert data["path"] == list(f.PATH)
    assert data["panels"] == list(map(list, f.PANELS))
    for name, rec in replay["readings"].items():
        for key, row in rec.items():
            np.testing.assert_allclose(
                data["readings"][name][key], row, rtol=0, atol=2e-11
            )
    return data["readings"]


def independent_action(s, n, j, charge, name):
    # Direct field mean over each actual sharp hop's two endpoints.
    def price(k, i, beta, step):
        a, b = s + k, s + max(n, 2 * n - 1 - k)
        x = (a, b)[i]
        y = (a, b)[beta] + 2 * j
        bias = -1 if charge == 1 else 3
        return sum(
            (bias + int(x <= e) + charge * int(y <= e)) ** 2
            * (
                1.5
                if (
                    (name == "cut" and e == 2)
                    or (name == "late" and step == 4 and e == 5)
                )
                else 1.0
            )
            for e in range(11)
        )

    return sum(
        (-1) ** (i + beta) * (price(t - 1, i, beta, t) + price(t, i, beta, t)) / 216
        for i, beta, t in product(range(2), range(2), range(1, n + 1))
    )


def test_forecasts_and_controls(receipt):
    for name, row in receipt.items():
        for key, charge in (("positive", 1), ("lower", -3)):
            expected = [
                (pi / 4 if n > j else 0) - independent_action(s, n, j, charge, name)
                for s, n, j in f.PANELS
            ]
            assert min(abs(f.fringes(row[key])).flat) > 0.00096
            assert f.phases(row[key]) == pytest.approx(expected, abs=2e-11)
            # Detector gains and background per sharp companion, common to all taps.
            shifted = 0.10 + np.asarray(row[key]) * np.array([0.7, 0.9])[:, None]
            assert f.phases(shifted) == pytest.approx(expected, abs=2e-11)
        costs = np.ones(7) / 108
        if name == "cut":
            costs[0] *= 1.5
        assert row["prices"] == pytest.approx(costs, abs=1e-11)
        residual = np.array(row["exposure"][7:]) - row["held_prediction"]
        target = np.zeros(5)
        if name == "late":
            target[2] = 1 / 216
        assert residual == pytest.approx(target, abs=2e-11)
    assert (
        np.max(
            abs(
                np.array(receipt["native"]["positive"])
                - receipt["one_body"]["positive"]
            )
        )
        > 0.02
    )


def test_precision():
    rows = np.array([f.predict(x)[1] for x in np.eye(7)]).T
    assert abs(rows).sum(axis=1).max() == pytest.approx(23 / 3)
    assert (1 + 23 / 3) * asin(sqrt(2) * 1e-7 / 0.00096) < 0.00128 < 1 / 432
