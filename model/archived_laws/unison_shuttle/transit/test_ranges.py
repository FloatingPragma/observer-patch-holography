"""Exact conditional range tests on the archived lags and synthetic controls."""

from fractions import Fraction
from hashlib import sha256
from itertools import permutations
import json
from math import ceil, sqrt

import numpy as np
import pytest

from . import audit_ranges, ranges, surveys

NAMES = ("717002", "818010", "919006", "1020040")
GAPS = (
    (164, 117, 124, 29),
    (140, 115, 162, 84),
    (180, 244, 209, 160),
    (147, 331, 173, 196),
)
CYCLES = (
    ("1", "736/637"),
    ("1", "66144/66043"),
    ("300/299", "31003/31000"),
    ("88/87", "2444/2057"),
)


def report():
    data = json.loads((ranges.HERE / "ranges.json").read_bytes())
    assert (
        data["plan"]
        == sha256((ranges.HERE / "RANGES_PLAN.md").read_bytes()).hexdigest()
    )
    assert data["homes"] == list(ranges.STATIONS) == [0, 654, 572, 1204, 1019]
    return data["histories"]


@pytest.mark.parametrize("index", range(4))
def test_record(index):
    name = NAMES[index]
    row = report()[name]
    key, pin = surveys.ARCHIVES[index]
    assert key == f"shuttle/L3-{name}/quiet"
    assert row["manifest"] == sha256((pin / "manifest.json").read_bytes()).hexdigest()
    panels = row["panels"]
    assert [p["label"] for p in panels] == [100, 200, 300, 400]
    inputs = []
    for p, gap in zip(panels, GAPS[index], strict=True):
        f, past = np.array(p["F"]), np.array(p["P"])
        inputs.append((p["label"], f, past))
        for matrix in (f, past):
            assert matrix.shape == (5, 5)
            np.testing.assert_array_equal(matrix == 0, np.eye(5, dtype=bool))
            assert matrix.min() == 0 and matrix.max() <= 14
        assert np.count_nonzero(f != past) == p["unequal"] > 0
        assert abs(f - past).max() == p["worst"]
        audit_ranges.check_tetra(f, p["tetra"])
        assert [q["lower"] < 0 < q["upper"] for q in p["tetra"]] == [
            True,
            False,
            False,
            True,
        ]
        assert p["tetra"][1]["upper"] < 0 and p["tetra"][2]["upper"] < 0
        assert audit_ranges.obstruction(f) == gap
        assert p["prediction"] is None
        audit_ranges.check_clock([p], p["clock"])
    assert ranges.score(inputs) == {"panels": panels, "clock": row["clock"]}
    audit_ranges.check_clock(panels, row["clock"])
    strengthened = audit_ranges.check_clock(panels, None, mix=True)
    assert strengthened == [(2, Fraction(val)) for val in CYCLES[index]]


def test_cross_label_witness():
    panels = report()["818010"]["panels"]
    assert all(p is None for p in report()["818010"]["clock"].values())

    def bounds(i, j):
        low, high = set(), set()
        for p in panels:
            t, f, b = p["label"], p["F"][i][j], p["P"][i][j]
            low.update(((t, t + f - 1), (t - b + 1, t)))
            high.update(((t, t + f), (t - b, t)))
        return low, high

    def ratio(i, j, unreachable, reachable, expand):
        low, high = bounds(i, j)
        assert unreachable in low and reachable in high
        ds, dr = np.subtract(reachable, unreachable).tolist()
        assert (ds > 0 and dr > 0) if expand else (ds < 0 and dr < 0)
        return Fraction(ds, dr) if expand else Fraction(dr, ds)

    assert ratio(3, 4, (287, 300), (300, 313), True) == 1
    assert ratio(4, 3, (200, 212), (300, 312), True) == 1
    x = ratio(1, 0, (400, 412), (87, 100), False)
    y = ratio(0, 1, (300, 312), (89, 100), False)
    assert x * y == Fraction(66144, 66043) > 1


def test_exact_vertex_control_and_withheld_distance():
    # Algebra only. Four points of a regular tetrahedron of side 10.
    # The fifth point can occupy either reflection of the fourth.
    mid = np.full((5, 5), 20)
    np.fill_diagonal(mid, 0)
    triple = (1, 2, 3)
    fit = ranges.tetra(mid, (0, *triple))
    assert fit["lower"] > 0 and fit["all_positive"]
    # Six doubled-length midpoints equal 20. The audit uses F+F'−1.
    f = np.triu(np.full((5, 5), 10), 1) + np.tril(np.full((5, 5), 11), -1)
    exact = list(audit_ranges.vertices(f, triple))
    assert len(exact) == 64
    assert (min(exact), max(exact)) == (fit["lower"], fit["upper"])
    ref = ranges.complete(mid)
    np.testing.assert_allclose(ref["distances"], [0, 20 * sqrt(2 / 3)], atol=1e-12)
    mid[3, 4] = mid[4, 3] = 129
    assert ranges.complete(mid) == ref


def test_static_stations_with_unequal_rates():
    # Proper times are affine functions of each station's label.
    # Positive constant travel intervals always give consistent rates.
    rates = [995, 998, 1000, 1001, 1004]
    offsets = [0, -243, 30, 5, 318]
    panels = []
    for t in ranges.LABELS:
        f, p = np.zeros((2, 5, 5), dtype=int)
        for i, j in permutations(range(5), 2):
            duration = 12500 + (rates[i] - rates[j]) * t + offsets[i] - offsets[j]
            f[i, j] = ceil(Fraction(duration, rates[j]))
            p[i, j] = ceil(Fraction(duration, rates[i]))
        panels.append(dict(label=t, F=f.tolist(), P=p.tolist()))
    assert any(p["F"] != p["P"] for p in panels)
    assert ranges.clock(panels) == {"expanding": None, "contracting": None}
    for expand in (True, False):
        g = audit_ranges.inequalities(panels, expand, mix=True)
        assert audit_ranges.circuit(g) is None
        for i, j in permutations(range(5), 2):
            assert rates[j] > g[i, j] * rates[i]


def test_incomplete_threshold():
    data = np.array([[0, 1], [1, 1]], dtype=np.uint8)
    with pytest.raises(ValueError, match="threshold"):
        ranges.thresholds(data, [0, 1])
    with pytest.raises(ValueError, match="dropped"):
        ranges.thresholds(np.array([[3, 3], [1, 2], [3, 3]], dtype=np.uint8), [0, 1])
