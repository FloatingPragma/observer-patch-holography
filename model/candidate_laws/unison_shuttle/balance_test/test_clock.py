"""Offline check of the paired sign comparisons and continuous likelihood cover."""

from hashlib import sha256
import json
from math import fsum, log, pi, sqrt

import numpy as np
import pytest

from . import clock

HERE = clock.HERE
BOOK = json.loads((HERE / "clock.json").read_bytes())
PINS = json.loads((HERE / "records.json").read_bytes())["histories"]
GRID = np.arange(-64, 65) / 64


def count_tail(k, p):
    mass = np.zeros(len(p) + 1)
    mass[0] = 1
    for n, x in enumerate(p):
        mass[1 : n + 2] = (1 - x) * mass[1 : n + 2] + x * mass[: n + 1]
        mass[0] *= 1 - x
    assert fsum(mass) == pytest.approx(1.0, abs=1e-12)
    return min(1.0, 2 * fsum(mass[: k + 1]), 2 * fsum(mass[k:]))


def mask(ranges):
    cells = (GRID[:-1] + GRID[1:]) / 2
    used = np.zeros(len(cells), bool)
    for left, right in ranges:
        assert left in GRID and right in GRID and left < right
        used |= (cells > left) & (cells < right)
    return used


def continuous(nominal, grid, exposure):
    # A tangent at the midpoint of the raised chord bounds log p.
    # Sum the two endpoint tangents separately, then take the maximum.
    diameter = np.ptp(clock.pairs.law.FREQUENCIES)
    assert diameter == pytest.approx((3 + sqrt(5)) / 2)
    D = exposure * (pi / 6) * diameter
    assert (abs(np.diff(grid, n=2, axis=1)) <= (D[:, None] / 64) ** 2 + 1e-12).all()
    midpoint = (grid[:, :-1] + grid[:, 1:]) / 2
    pad = (D[:, None] / 64) ** 2 / 8 + 1e-10
    m = midpoint + pad
    left, right = [
        (np.log(m) + (end + pad) / m - 1).sum(0) for end in (grid[:, :-1], grid[:, 1:])
    ]
    ceiling = np.maximum(left, right)
    np.testing.assert_allclose(clock.upper(grid, D), ceiling, rtol=0, atol=1e-9)
    ll = np.log(grid).sum(0)
    assert np.all(ceiling + 1e-9 >= np.maximum(ll[:-1], ll[1:]))
    base = fsum(log(v - 1e-10) for v in nominal)
    return base - ceiling <= log(2400)


@pytest.mark.parametrize("seed", clock.ROOTS)
def test_history(seed):
    d = clock.load(seed)
    ref = BOOK["histories"][seed]
    actual = clock.compare(d)
    assert len(d["sign"]) == 2 * PINS[seed]["pairs"]
    assert 0 <= PINS[seed]["perturbation"] < 1e-10
    assert np.all(abs(d["sign"]) == 1)
    assert np.all((d["t"] >= 2) & (d["t"] <= 22) & (d["first"] >= 1))
    assert ((d["grid"] > 0) & (d["grid"] < 1)).all()
    wait = d["t"] - d["first"] + 1
    assert np.all((d["exposure"] >= 0) & (d["exposure"] < wait))
    p = abs(d["u"] + d["v"]) ** 2
    np.testing.assert_allclose(d["p"], p, rtol=0, atol=1e-12)
    for col, g in enumerate((1, 0.5, 0.25, -0.5, -1), start=3):
        np.testing.assert_allclose(
            d["grid"][:, int(64 * (1 + g))], p[:, col], atol=1e-12, rtol=0
        )
    common = np.ones(128, bool)
    for name, q in (("single", 0), ("positive", 1), ("negative", -1), ("all", None)):
        use = d["q"] == q if q is not None else np.ones(len(p), bool)
        plus = d["sign"][use] > 0
        k = int(plus.sum())
        observed = np.where(plus[:, None], p[use], 1 - p[use])
        ratios = np.log(observed[:, :1] / observed[:, 1:]).sum(0)
        # Allow independent 1e-9 probability errors on each side.
        for err in (1e-9, -1e-9):
            worst = np.log((observed[:, :1] - err) / (observed[:, 1:] + err)).sum(0)
            np.testing.assert_array_equal(
                np.trunc(np.clip(worst / log(36000), -1, 1)),
                np.trunc(np.clip(ratios / log(36000), -1, 1)),
            )
        grid = np.where(plus[:, None], d["grid"][use], 1 - d["grid"][use])
        good = continuous(observed[:, 0], grid, d["exposure"][use])
        common &= good
        for row in (ref[name], actual[name]):
            assert (row["n"], row["plus"], row["waits"]) == (
                len(plus),
                k,
                int(wait[use].sum()),
            )
            assert row["exposure"] == pytest.approx(fsum(d["exposure"][use]), abs=1e-9)
            assert row["expected"] == pytest.approx(fsum(p[use, 0]), abs=1e-9)
            assert row["tail"] == pytest.approx(count_tail(k, p[use, 0]), abs=1e-10)
            np.testing.assert_allclose(row["log_ratio"], ratios, rtol=0, atol=1e-8)
            np.testing.assert_array_equal(mask(row["ranges"]), good)
    assert actual["common"] == ref["common"]
    np.testing.assert_array_equal(mask(ref["common"]), common)


def test_pins_and_alias_control():
    assert BOOK["records"] == sha256((HERE / "records.json").read_bytes()).hexdigest()
    assert BOOK["point"] == pytest.approx(log(36000))
    assert BOOK["continuous"] == pytest.approx(log(2400))
    assert BOOK["padding"] == 1e-10 and BOOK["grid_intervals"] == 128
    np.testing.assert_array_equal(clock.pairs.GRID, GRID)
    # p=.01+.98*sin²(pi*64*g) is low at every node but high at each midpoint.
    grid = np.full((1, 129), 0.01)
    assert (clock.upper(grid, np.array([2 * pi * 64])) >= log(0.99)).all()
    assert (clock.upper(grid, np.zeros(1)) < log(0.99)).all()
    use = np.zeros(128, bool)
    use[[0, 24, 25, 127]] = True
    assert len(clock.ranges(use)) == 3
    np.testing.assert_array_equal(mask(clock.ranges(use)), use)
