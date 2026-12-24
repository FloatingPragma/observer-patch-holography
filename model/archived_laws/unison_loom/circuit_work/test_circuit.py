"""Constructive checks for the two laws on the same opening, including failures."""

import copy
import numpy as np
import pytest
from .. import law
from .audit import geometry
from .measure import read
from .opening import chart, prepare, Draws
from .release import BOOKINGS, compare, settle
from ...chime import sphere


def test_circuit():
    faces = sphere.sphere(1).tolist()
    C, expected, probe = geometry(dict(faces=faces))
    cap = 4.8 / abs(C).sum(axis=0)
    assert abs(C.T @ expected) @ cap == pytest.approx(35.2)
    assert abs(C.T @ probe) @ cap == pytest.approx(1.92)
    for seed in range(8):
        ballot = np.random.default_rng(seed).permutation(80)
        order, idx, gains, vacancy, walk, r = chart(ballot)
        np.testing.assert_array_equal(gains, expected)
        np.testing.assert_array_equal(r, probe)
        assert vacancy == 40 and walk == [0, 15, 10, 24, 2]
        for direction in (1, -1):
            for run in (True, False):
                loads, choice = prepare(ballot, direction, run)
                x = loads.copy()
                for (i, j), k in zip(order, idx, strict=True):
                    a, b = x[i], x[j]
                    assert abs(a - b) <= 1
                    x[i], x[j] = sorted((a, b), reverse=bool(choice[k] > 0))
                    assert x[i] - a == run * direction * gains[k]
                np.testing.assert_array_equal(x, loads)


def test_sorting_only_conditions_the_difference():
    draws = Draws(15, 1, 1, True)
    base = copy.deepcopy(draws.generator)
    raw = base.normal(size=(2, 120))
    pair = draws.normal((2, 120))
    np.testing.assert_array_equal(pair.sum(0), raw.sum(0))
    assert np.all((pair[0] - pair[1]) * draws.choice >= 0)
    np.testing.assert_array_equal(draws.normal((2, 120)), base.normal(size=(2, 120)))
    compare(
        law.simulate(1, 6092), law.simulate(1, 6092, draws=np.random.default_rng(6092)), hands=True
    )


def test_source_and_holds():
    for booking in BOOKINGS[:2]:
        _, orient, n, run = booking
        s = settle("spindle", booking)
        l = settle("loom", booking)
        compare(s, l, hands=False)
        with pytest.raises(ValueError):
            compare(s, l, hands=True)
        a = read(s, n, orient, run)
        assert a["four"]["minimum"] == pytest.approx(n * (4 * run - 1.92))
        assert a["all"]["minimum"] == pytest.approx(n * (60 * run - 35.2))
        assert a["all"]["se"] == pytest.approx(90**0.5)
        for key in ("four", "all"):
            assert abs(a[key]["residual"]) < 3
        with pytest.raises(ValueError):
            read(s, n, orient, not run)
        with pytest.raises(ValueError):
            read(s, n, -orient, run)
        s[1]["close"][0, 0] += 1
        with pytest.raises(ValueError):
            read(s, n, orient, run)


@pytest.mark.parametrize(
    "arg", [(1, 0, 2, True), (1, True, 2, False), (1, 1, 0, False), (1, 1, 2, 1)]
)
def test_bad_input(arg):
    with pytest.raises(ValueError):
        Draws(*arg)
