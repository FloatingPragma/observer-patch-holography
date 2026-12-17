"""Independent timing, algebra, controls and off-plane geometry checks."""

from itertools import combinations
from math import floor, sqrt

import numpy as np
import pytest

from . import drift_angle as a
from .test_motion import same, saved


def test_deposit_and_targets():
    d = a.make()
    same(d, saved("drift_angle"))
    t = d["causal"]
    assert t["opposite_control"]["different"] == 45
    assert t["opposite_control"]["least_margin"] > 0.03681
    assert d["raw_pilot_discrepancy"] < 1e-11
    assert len(t["cohorts_last_interval"]) == 10
    assert min(t["cohorts_last_interval"].values()) > 7 * 10**9
    assert t["BC_AD_AC_AE"]["six_volume"][0] > 0.144
    assert d["legs"]["AE"][0] > 8.4 > t["label_blind_AE"][1]
    for x in (d, t):
        assert x["controls"]["shorter_rejected"] == 43
        assert x["field"]["turned_max"] < 1e-7
        for q in x["field"]["stops"]:
            assert q["tests"] == 80 and q["max_error"] < 1.11e-7
            assert q["raw_failures"] == 79


def test_triggers_and_unique_incidence():
    # An independent pilot evaluation using adjacent vector differences.
    trip = saved("drift_angle")["causal"]
    x = np.vstack(
        [np.zeros(12), np.cumsum(saved("free_pair")["signed_pilots"], axis=0) / 2]
    )
    system = []
    for i, (row, n) in enumerate(trip["bin_squares"].items()):
        expected = 0
        true = 0
        count = np.zeros(10)
        assert len(set(row.replace(" ", ""))) == 4
        for j, (p, q) in enumerate(zip(*row.split(), strict=True)):
            d = np.linalg.norm(x[a.NAMES.index(p)] - x[a.NAMES.index(q)]) ** 2
            count[a.SITES.index(a.key(p, q))] += 1
            g = 1 + (i + j) % 5 / 4
            expected += (floor(a.TICKS * sqrt(d + (0.001 / g) ** 2)) + 1) ** 2
            true += d
        system.append(count)
        assert expected == n and a.bound(n).lo <= true <= a.bound(n).hi
    assert abs(round(np.linalg.det(system))) == 2
    assert np.linalg.matrix_rank(system[:-1]) == 9
    assert all(v[a.SITES.index("AE")] == 0 for v in system[:-1])


def test_dimension_free_projection_and_unseen_sign():
    # Reflection in BCD is invisible without a final crossed record.
    points = {
        "A": np.array([1, 2, 3]),
        "B": np.array([0, 0, 0]),
        "C": np.array([1, 0, 0]),
        "D": np.array([0, 1, 0]),
        "E": np.array([2, -1, 2]),
    }

    def read():
        def d(key):
            u, v = key
            x = points[u] - points[v]
            return int(x @ x)

        return {
            row: a.const(sum(d(x) for x in a.legs(row))) for row in [*a.ROWS, a.EXTRA]
        }

    first = read()
    points["E"][2] *= -1
    other = read()
    assert all(first[k] == other[k] for k in a.ROWS)
    lo, hi = [a.center(a.infer(r)[0]["AE"]) for r in (first, other)]
    segment = a.infer({k: first[k] for k in a.ROWS})[0]["AE"]
    assert lo == 11 and hi == 35 and segment.lo <= lo < hi <= segment.hi
    assert a.frame(a.infer(first)[0])[0][0, 9] != a.frame(a.infer(other)[0])[0][0, 9]


def test_held_orientations_and_controls():
    surf = saved("birth_surface_signs")
    scans = surf["probes"]["raw"]

    def fixed():
        return {row: a.delay(scans, surf["digits"], row) for row in a.ROWS}

    base = fixed()
    for i, j in combinations(range(10), 2):
        if f"{a.SITES[i]} {a.SITES[j]}" not in a.ROWS:
            scans[1][i][j] = [0, 0]
    assert base == fixed()
    scans[1][0][a.SITES.index("CE")] = [0, 0]
    with pytest.raises(ValueError, match="ratio"):
        fixed()
    # Same centre and lengths approaching the same value, orthogonal arms.
    for eps in (0.1, 0.001):
        r = 1 + eps
        best = sqrt(1 + r * r)
        assert best / eps > 1.4 / eps


def test_mirror_control_changes_when_relative_side_changes():
    r = saved("drift_angle")
    surf = saved("birth_surface_signs")
    d, _ = a.infer({x: a.bound(v) for x, v in r["causal"]["bin_squares"].items()})
    details = a.frame(d)[2]
    x, y = "AB", "DE"
    q = sum(details[f"{x} {y}"]["range2"]) / 2 + sqrt(a.center(d[x]) * a.center(d[y]))
    surf["probes"]["turned"][0][0][9][0] = round(9 / (9 + q) * surf["digits"])
    with pytest.raises(ValueError, match="normal"):
        a.mirror(surf, d, details)
