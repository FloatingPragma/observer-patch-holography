"""Reconstruct the two-column bounds from probabilities and check the floors."""

import json
from math import hypot, pi, sqrt

import numpy as np

from . import free_pair_gap as p

DATA = json.loads(p.OUT.read_bytes())
EPS = 1e-8
COLUMN = 1e-5


def readings(x):
    return np.array(x) / p.UNIT


def low(probes):
    a, b, x, y = probes
    m = (a + b) / 2
    return m - hypot((a - b) / 2, x - m, y - m)


def floor(rates):
    return 1e6 * (sqrt(low(readings(rates)) - 4 * EPS) - COLUMN) ** 2


def mean(row):
    return 4 * readings(row["electric"]) + pi / 2 * readings(row["odd"])


def test_thresholds():
    assert 2 * (2e-11 + 1.1e-10) / 0.000029 < COLUMN
    price_error = (4 + pi / 2) * (4 * EPS + 2 * COLUMN + COLUMN**2)
    for side, launch, arrival, gap, cheap, first, minimum in [
        ("N", 0.461, 5900, 70, 7.9, 0.33, 86),
        ("P", 0.528, 12300, 606, 247, 369, 1173),
    ]:
        row = DATA[side]
        last = row["12"]
        assert low(mean(row)) - price_error > launch
        assert floor(row["least_hit"]) > minimum
        assert floor(row["8"]["third"]) > first
        assert floor(last["gap"]) > arrival
        assert floor(last["tagged"]) > gap
        assert floor(last["third"]) > cheap
        assert not any(row["held_gap"] + row["4"]["gap"] + row["8"]["bottom"])
        delta = mean(last) - mean(row)
        if side == "N":
            assert not any(last["bottom"])
            assert low(delta) - 2 * price_error > 0.076
        else:
            assert floor(last["bottom"]) > 0.9
            assert max(delta[:2]) + 2 * price_error < -0.0008
            assert delta[2] - 2 * price_error > 0.05
            assert delta[3] + 2 * price_error < -0.068


def test_support():
    # At least two vacancies reach no farther than the rightward cone
    # from site 1, regardless of which opening moved which neutral label.
    layers = json.loads(p.old.OUT.read_bytes())["layers"]
    right = 1
    for step in range(12):
        if right in layers[step % 4]:
            right += 1
        if step == 7:
            assert right == 4
    assert right == 6
    for side in "NP":
        panel, _ = p.t.f.panel(side)
        (w, _, _, _), src = p.t.extension(panel, side)
        values = np.cumsum(np.choose(w, [0, 1, 1, 1, 0, -3]), 1) - 3 * (side == "P")
        price = (values**2).sum(1)
        lower = DATA[side]["least"]
        gap = (w[:, 0] == 4) & (w[:, 1] == 0)
        assert (
            min(price[src]) == min(price[gap]) == lower == (12 if side == "N" else 29)
        )
        ranks = w[w != 0].reshape(-1, 3, 3)
        valid = ((ranks == 1).sum(2) == 2).all(1)
        even = (w[:, 5] == w[:, 6]) & (
            (w[:, 5] != 1) | ((w[:, :5] == 1).sum(1) % 2 == 0)
        )
        hits = w[valid & even & gap & (price == lower)]
        assert len(hits) > 0
        second = np.where(hits == 0)[1].reshape(-1, 3)[:, 1]
        assert min(second) > (6 if side == "N" else 4)


def test_replay():
    rows = p.read()
    for side in "NP":
        x = rows.pop(side)
        for key, expected in DATA[side].items():
            if isinstance(expected, dict):
                for k, rates in expected.items():
                    np.testing.assert_allclose(x[key][k], rates, atol=32, rtol=0)
            else:
                np.testing.assert_allclose(
                    x[key], expected, atol=0 if key == "least" else 32, rtol=0
                )
    assert rows == {key: DATA[key] for key in ("unit", "inputs")}
