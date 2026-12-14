"""Check the brackets, endpoint placement, and paths independently."""

from fractions import Fraction as F
import json
from math import log, sqrt

from . import positive_order as p


def test_dependencies_and_flat_clock():
    receipt = p.run()
    assert receipt == json.loads(p.OUT.read_bytes())
    panel = json.loads(p.clock.PANEL.read_bytes())
    t = receipt["last_inclusive"]
    assert t == [13952, 13951, 13951, 13951, 10238, 10237, 10239]
    assert receipt["max_K_in_past_or_self"] == [
        10223,
        10223,
        10223,
        10223,
        10237,
        10235,
        10239,
    ]
    total = 0
    for i, row in enumerate(panel["direct_records"]):
        for j, lag in enumerate(row):
            first = lag if i != j else 1
            assert first >= 1
            count = sum(max(0, t[j] - n - first + 1) for n in range(t[i] + 1))
            assert count == panel["record_order"]["ancestor_pairs"][i][j]
            total += count
    assert total == receipt["dependencies"] == 2910648918
    assert receipt["flat"]["mass_length_K_light_ticks"] == 0
    assert receipt["measured_mass"] is None


def test_four_elapsed_intervals():
    # Eliminate the free epoch from all adjacent hits. Only starts at the
    # two ends matter for each direction under constant optical rates.
    n = 10238
    for d in [F(0), F(1, 2), F(1)]:
        low, high = p.interval(n, d)
        assert low <= 1 <= high
        for ratio in [low, high, low - F(1, 10**8), high + F(1, 10**8)]:
            earliest = max(j + d - (j + 1) * ratio for j in (0, n - 1))
            latest = min(j + 1 - d - j * ratio for j in (0, n))
            assert (earliest <= latest) == (low <= ratio <= high)
    assert p.interval(n, F(0))[1] < F(10002, 10000)


def test_radial_controls_and_distinct_receipts():
    # Integrate the vacuum optical length in closed form rather than using
    # the constant upper bound on 1/f. Check every possible K edge.
    for name in ("flat", "shell"):
        case = p.run()[name]
        h, r = case["compactness"], case["radius_K_light_ticks"]
        z = sqrt((1 - h / 2) / (1 - h))
        outer = r * sqrt(1 - h / 2) * (1 + h * log((2 - h) / (1 - h)))
        d = r * z + outer
        assert d < case["outer_distance_upper"]
        assert min(0.5 + j * (1 - z) + 1 for j in range(10239)) > d
        assert min((j + 1) * z - 0.5 - j for j in range(10239)) > d
        assert r * z < 1
        assert h * r / 2 <= d * (z - 1) + 1e-15
        assert 2 * d * (1 - d) / 10237 <= 1 / 20474
        # A's home is accessible at K(0) but recorded only at K(1).
        assert d < 0.5
    assert 0.0000488 < p.run()["shell"]["mass_length_K_light_ticks"] < 1 / 20474
