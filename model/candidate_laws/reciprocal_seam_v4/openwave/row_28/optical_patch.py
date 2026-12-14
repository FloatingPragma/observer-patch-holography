"""One angular and one reciprocal-clock constraint on the static patch."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from . import census, expansion as e

OUT = Path(__file__).with_suffix(".json")
PIN = "18811a90d31c2bbd0367e8d24cf6d854d32d0ed53bad9fe0ffca188fa77cd4d5"
MIN_RADIUS = 10**7


def limits(panel, rows):
    """Outward bounds for the static optical metric, in central light ticks."""
    d = panel["direct_records"]
    last = panel["productive_ticks"]
    gap = d[0][4]
    assert gap == d[4][0] == 3728
    assert all(
        d[0][i] == d[i][0] == 1 and d[i][4] == d[4][i] == gap - 1 for i in (1, 3)
    )
    r, s = (row["arrivals"] for row in rows)
    n = s[0]
    assert n == 2938 and r[0] == s[3] == n + 1 and r[3] == n and s[1] == n - 1
    assert n <= last[1] and n <= last[3] and n + 1 <= last[0]
    start, end = gap, last[0] - gap
    assert start < end <= last[4] and n - 1 + gap - 1 <= last[4]
    x = F(7, 10)
    k = x / (gap - 1)

    def slope(length):
        return 1 / F(length) + length * k**2 / 3

    def angular(row):
        a, b = row[0], row[4]
        assert 0 <= b - 1 - gap < a <= last[0] and b <= last[4]
        return (a - b + 1 + gap) * (slope(gap - 1) + slope(F(a - 1, 2)))

    first, second = angular(r), angular(s)
    u, v, w = F(78, 1000), F(4602, 10000), F(4, 10000)
    assert 2 * first < u * u and 0 < second < v < 1
    assert second * (2 - second) < v**2
    assert slope(F(n - 1, 2) - 1) / 2 < w
    assert u + 2 * v + w < 1
    mean_slack = F(1, end - start)
    factor = 1 + x * x / 2 + x**4 / 24
    ceiling = (1 + mean_slack) / factor
    assert ceiling < F(797, 1000)
    return dict(
        common_N3=n,
        B_bracket_counts=[start, end],
        mean_coordinate_tick_error_lt=str(mean_slack),
        optical_distance_over_radius_required_gt=str(x),
        trial_one_plus_cosine_lt=[str(first), str(second)],
        trial_required_one_lt=str(u + 2 * v + w),
        central_station_B_proper_mean_required_lt=str(ceiling),
    )


def slack(panel, rows, coordinates):
    """Allow one extra relation. Bound all optical lengths and all clock stamps."""
    # At most 4000 optical units from C. Enclose cosh(z)-1 and sinhc(z)-1.
    z2 = F(4000, MIN_RADIUS) ** 2
    stamp = max(panel["productive_ticks"]) * z2 / (2 * (1 - z2))
    stretch = 4000 * z2 / (6 * (1 - z2))
    margin = F(15, 10000)
    assert stamp + stretch < margin
    assert all(sum(i * i for i in p) < 4000000**2 for p in coordinates)
    assert coordinates[0] == [0, 0, 0] and len({tuple(p) for p in coordinates}) == 9
    for i in range(7):
        for j in range(i + 1, 9):
            if j < 7:
                d = panel["direct_records"][i][j]
                assert d == panel["direct_records"][j][i]
            else:
                d = rows[j - 7]["arrivals"][i] - int((i, j) == (3, 8))
            assert 1 <= d <= 8000
            square = sum((a - b) ** 2 for a, b in zip(coordinates[i], coordinates[j]))
            assert ((d - 1 + margin) * 1000) ** 2 < square
            assert square < ((d - margin) * 1000) ** 2
    # At most 8000 between any two supplied positions.
    assert stamp + 2 * stretch < margin
    assert 4 * census.pi_bounds()[1] * MIN_RADIUS**2 < census.PIXEL * census.CELLS
    return dict(
        trial_radius_at_least=MIN_RADIUS,
        central_light_ticks=True,
        stamp_error_le=str(stamp),
        distance_error_le=str(2 * stretch),
        joint_error_lt=str(margin),
        extra_relation=[rows[1]["origin"], e.IDS[3], 2938],
    )


def read():
    assert e.digest(e.RECORD) == PIN
    records = e.read()
    assert records == json.loads(e.RECORD.read_bytes())
    assert census.shared()["manifest"] == records["manifest_sha256"]
    panel = json.loads(e.archive.PANEL.read_bytes())
    rows = records["receipts"]
    return dict(
        receipt_sha256=PIN,
        manifest_sha256=e.MANIFEST,
        exclusion=limits(panel, rows),
        control=slack(panel, rows, records["control"]["supplied_coordinates_milli"]),
        measured_proper_lapse=None,
        measured_horizon=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = json.dumps(read(), indent=2) + "\n"
    if cli.parse_args().write:
        OUT.write_text(result)
    assert result == OUT.read_text()
    print(result, end="")
