"""Independent controls for the distant-moment inference."""

from fractions import Fraction as F
from itertools import product
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_01.distant_moments import (
    read as r,
)


def cumulants(m):
    _, a, b, c, d = m
    return [
        a,
        b - a * a,
        c - 3 * a * b + 2 * a**3,
        d - 4 * a * c - 3 * b * b + 12 * b * a * a - 6 * a**4,
    ]


@pytest.fixture(scope="module")
def geometry():
    return r.geometry()


def test_moments(geometry):
    data = json.loads((r.HERE / "receipt.json").read_bytes())
    curve, shot = geometry
    assert shot == data["archived_shot"]
    bank = r.native_bank()
    records = [[F(x) for x in v] for v in data["counts_2_to_17"]]
    assert [r.signal(g, bank) for g in curve[2:18]] == records
    assert r.recover(curve, records) == r.tensor(bank)
    assert (
        r.endpoints(r.recover(curve, records))
        == data["checks"]["registered"]["sources"]
    )
    # A mismatched baseline breaks even the overdetermined variance fit.
    records[0] = r.moments((F(1),))
    # Mean held fixed, variance changed, hence inconsistent second order.
    with pytest.raises(AssertionError):
        r.recover(curve, records)


def test_first(geometry):
    curve, _ = geometry
    g = curve[3]
    for shares in [
        (0, 3),
        (F(3, 4), F(9, 4)),
        (F(3, 2),) * 2,
        (-4, 7),
        (F(-3, 2), F(9, 2)) + 6 * (F(3, 2),),
    ]:
        bank = list(product(shares, repeat=3))
        observed = cumulants(r.signal(g, bank))
        background = cumulants(r.moments(r.BACKGROUND))
        inferred = [
            (a - b) / sum(x**n for x in g)
            for n, (a, b) in enumerate(zip(observed, background), 1)
        ]
        assert inferred == cumulants(r.moments(shares))
    assert r.signal(curve[2], bank) == r.moments(r.BACKGROUND)
    assert r.moments(shares)[:4] == r.moments((0, 3))[:4]
    assert r.moments(shares)[4] != r.moments((0, 3))[4]


def test_correlated_blank(geometry):
    # One hidden sign for each of the two active contacts at count 3.
    # Conditional on the shots, change both that sign and the current.
    g = geometry[0][3][1:]

    def dot(y):
        return sum(a * b for a, b in zip(g, y))

    noise = list(product((F(-3, 8), F(3, 8)), repeat=2))
    assert sorted(map(dot, noise)) == sorted(-dot(z) for z in noise)
    for x, z in product(product((0, 3), repeat=2), noise):
        other = tuple(i + 2 * j for i, j in zip(x, z))
        assert not set(other) & {0, 3}
        assert dot(x) + dot(z) == dot(other) - dot(z)


def test_correlations_and_support(geometry):
    curve, _ = geometry
    bank = [(F(0), F(3), F(3)), (F(3), F(0), F(0))]
    got = r.recover(curve, [r.signal(g, bank) for g in curve[2:18]])
    assert got == r.tensor(bank) and got[1, 1, 0] == 0
    assert all(x["residual"] == "0" for x in r.endpoints(got))
    # Arbitrary nonzero gain and offset, and a third source with a different law.
    mixed = [(F(1), F(0), F(-2)), (F(5), F(6), F(8)), (F(-5), F(0), F(0))]
    assert r.recover(
        curve, [r.signal(g, mixed, (F(7),)) for g in curve[2:18]]
    ) == r.tensor(mixed)


def test_price():
    rows = json.loads((r.HERE / "receipt.json").read_bytes())["conditioning"]
    a, b, c, d = (F(x["alternate"]["max_pure_error_multiplier"], 10**9) for x in rows)
    radius = (
        d + 6 * c + 9 * b + 4 * a * (F(27, 2) + c) + 4 * a * (3 + a) * (F(9, 2) + b)
    )
    assert radius < F(1, 200)
    assert radius / ((3 - 2 * a) ** 4 * F(9, 256)) < F(18, 10000)
