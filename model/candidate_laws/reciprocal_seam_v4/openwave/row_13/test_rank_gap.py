"""Check the first-hit argument from order events and measured pass rates."""

from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import rank_gap as m


DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_signed_release():
    check(m.read(), DATA)
    for window in DATA["free"].values():
        for record in window.values():
            m.e.certify(
                [10000 * x for x in record["frequencies_1e8"]],
                10**6 * record["millionths"],
            )
    assert DATA["free"]["20"]["balanced_vacancy"]["millionths"] == 40864
    for trial in DATA["free"].values():
        for total, a, b in zip(
            *[
                trial[name]["frequencies_1e8"]
                for name in ("determinants", "floor", "higher")
            ],
            strict=True,
        ):
            assert abs(total - a - b) <= 1
    after = DATA["selected_20_to_24"]
    base = DATA["free"]["20"]["higher"]["frequencies_1e8"]
    for key in ("compact_octet", "closure"):
        record = after[key]
        k = record["conditional_1e4"]
        joint = record["frequencies_1e8"]
        m.e.certify([x * 10000 for x in joint], record["millionths"] * 10**6)
        m.e.certify(
            [x * 10000 - y * k for x, y in zip(joint, base, strict=True)], 10**6
        )
    # Test the width and support implications with absolute 3e-8 errors.
    c = F(19137, 10**6) - 16 * F(3, 10**8)
    assert c > F(1913, 10**5)
    assert c / (1 - c) > F(139, 1000) ** 2
    assert sum(base[:6]) * F(1, 10**8) - 6 * F(3, 10**8) > 9324 * F(39, 10**6)


def test_electric_and_hop_bounds():
    (w, _, _, f), _, _ = m.e.m.sector(12)
    q = np.asarray(m.e.m.Q)[w]
    i, j = np.nonzero((q[:, 1:] == 0) != (q[:, :-1] == 0))
    old = f[i, j]
    new = old + q[i, j + 1] - q[i, j]
    change = np.abs(old**2 - new**2)
    assert change.max() == 27
    g = np.pi / 4
    omega = np.hypot(g, np.unique(change) / 216)
    assert np.min((g * np.sin(omega) / omega) ** 2) > float(m.transfer()) > 0.49
    for values in (q != 0, w != 0):
        n = values[0].sum() // 2
        sites = np.nonzero(values)[1].reshape(len(w), 2 * n)
        separated = sites[:, n] > 1 + sites[:, n - 1]
        name = "charged" if n == 4 else "occupied"
        np.testing.assert_array_equal(m.masks(w)[name], separated)
    prefix = f[np.arange(len(w)), np.nonzero(q)[1].reshape(len(w), 8)[:, 3]]
    np.testing.assert_array_equal(
        m.masks(w)["unbalanced"], m.masks(w)["charged"] & (prefix != 0)
    )
    # When the two boundary contacts are blocked, the charged block
    # remains central. Its members can still rearrange internally.
    stuck = (
        (q[:, :2] == 0).all(1)
        & (q[:, 10:] == 0).all(1)
        & (w[:, 0] == 0)
        & (w[:, 11] == 0)
    )
    assert stuck.any() and not m.masks(w)["charged"][stuck].any()
    assert np.min((f[stuck] ** 2).sum(1)) == 12


@pytest.mark.parametrize("markers", [2, 4])
def test_shared_marker_identity(markers):
    # All sharp orders, with independent definitions by site and by rank.
    # Every identity is diagonal, so this includes coherent combinations.
    sites = np.array(list(combinations(range(12), markers)))
    rank = sites - np.arange(markers)
    active = np.ones((len(sites), 12), bool)
    active[np.arange(len(sites))[:, None], sites] = False
    n = (12 - markers) // 2
    for c in range(2 * n):
        for i in range(markers):
            pos = i + c
            u = (sites[:, i] == pos) & active[:, pos + 1]
            first = rank[:, i] == c
            if i + 1 < markers:
                second = rank[:, i + 1] == c
                v = (sites[:, i + 1] == pos + 1) & active[:, pos]
                assert np.array_equal(first & ~u, second & ~v)
            else:
                assert np.array_equal(first, u)
    # Iterate both error recurrences from the middle rather than summing
    # a geometric series. Each tagged rank gives the same denominator.
    for i in range(markers):
        a, b = 1, 0
        for d in (i, markers - 1 - i):
            slope, intercept = d + 1, d
            for _ in range(n):
                slope *= 6
                intercept = 6 * intercept + 7 + 6 * d
                a += slope
                b += intercept
        assert a == m.limit(markers)["rate_denominator"]
        assert b == m.limit(markers)["mean_limit"]


def test_floor_from_all_words():
    (w, _, _, cuts), _, _ = m.e.m.sector(12)
    zero = np.asarray(m.e.m.Q)[w] == 0
    c = np.cumsum(~zero, axis=1)
    D = (zero & (c % 2 == 1)).sum(1)
    E = (zero & (c % 4 == 2)).sum(1)
    assert np.all((cuts**2).sum(1) >= 12 + D + 4 * E)
    # Dual inequality on A,C,D,E. Residual equals 7 C / 4.
    assert (
        (
            151 * np.array([0, 0, 1, 4])
            - 10 * np.ones(4)
            - F(141, 24) * np.array([-1, -2, 24, 0])
            - F(594, 144) * np.array([-1, 0, 0, 144])
        )
        == [0, F(7, 4), 0, 0]
    ).all()
    floor = DATA["stationary_floor"]
    assert F(floor["mean_Q"]) == 12 + F(40, 151)
    assert F(floor["mean_per_visit"]) == F(floor["mean_Q"]) / 108


def test_at_most_one_encounter():
    # Include every way to permute six positives with other charges,
    # even patterns not fed to the postselection.
    arms = {(p, 0) for p in combinations(range(12), 6)}
    for layer in DATA["layers"]:
        for k in layer:
            out = set()
            for sites, count in arms:
                both = sites[2:4] == (k, k + 1)
                out.add((sites, count + int(both)))
                if (k in sites) != (k + 1 in sites):
                    moved = tuple(j + (k == j) - (k + 1 == j) for j in sites)
                    out.add((moved, count))
            arms = out
    assert max(n for _, n in arms) == 1
    swaps, d = m.e.projection()
    for i, s in enumerate(swaps):
        if i == 2:
            assert float(d @ s @ d) == pytest.approx(1 / 3)
        else:
            np.testing.assert_allclose(s @ d, -d, atol=1e-13, rtol=0)
