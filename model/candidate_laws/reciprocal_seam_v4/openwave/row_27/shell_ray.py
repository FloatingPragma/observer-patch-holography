"""Two received reports test the bearings allowed by the shell reconstruction."""

from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

from . import shell_order as s

OUT = Path(__file__).with_suffix(".json")
HOME = "18811a90d31c2bbd0367e8d24cf6d854d32d0ed53bad9fe0ffca188fa77cd4d5"
SMALL = F(5, 10**8)


def observed(panel, arrivals):
    d = panel["direct_records"]
    D = d[0][4]
    last = panel["productive_ticks"]
    R, S = arrivals
    n = S[0]
    assert n == 2938 and R[0] == S[3] == n + 1 and R[3] == n and S[1] == n - 1
    assert n - 1 + d[1][4] <= last[4] and d[1][4] == D - 1
    assert d[0][1] == d[0][3] == d[1][0] == d[3][0] == 1
    caps = []
    for row in arrivals:
        a, b = row[0], row[4]
        assert 0 <= b - 1 - D < last[0] and b <= last[4] and a <= last[0]
        assert F(a - 1, 2) - 1 > 1467
        caps.append(D + a - b + 1 + 2)
    assert caps == [5, 113]
    W = 3700
    rate = F(1, W) + F(1, 1467)
    assert 1 - max(caps) * rate > F(".892")
    assert F(max(caps), W) < F(".892") ** 2
    coeff = [F(1), F(".892")]
    errors = [F(".098"), F(".453")]
    for m, c, e in zip(caps, coeff, errors, strict=True):
        assert 1 + c * c - 2 * c * (1 - m * rate) < e * e
    b = coeff[1]
    assert 1 - b < errors[1]
    bound = b * errors[0] + 2 * errors[1]
    assert bound < 1
    return dict(common_stop=n, extra_length_lt=caps, required_one_lt=str(bound))


def one_miss(panel, arrivals, points):
    # Use the earlier supplied coordinates as optical polar vectors from A.
    def norm2(i, j):
        return sum(
            F(a - b, 1000) ** 2 for a, b in zip(points[i], points[j], strict=True)
        )

    assert norm2(4, 5) == norm2(4, 6) == F(".998") ** 2
    assert all(norm2(4, i) <= norm2(4, 0) for i in range(7))
    margin = F(".0015")
    for i, j in combinations(range(9), 2):
        if i >= 7:
            continue
        step = panel["direct_records"][i][j] if j < 7 else arrivals[j - 7][i]
        if (i, j) == (3, 8):
            step -= 1
        assert (step - 1 + margin) ** 2 < norm2(i, j) < (step - margin) ** 2
        assert norm2(i, j) < 8000**2
    assert (1 + SMALL) ** 2 * (1 - SMALL) > 1
    pad = SMALL * (max(panel["productive_ticks"]) + 12000)
    assert pad < margin
    return dict(max_h=str(SMALL), remaining_margin_gt=str(margin - pad))


def matched():
    # H on the near rim sends to N1. Only the seven-station order is assumed.
    h = s.H
    assert s.Z**2 * (1 - h) > 1 and s.RHO / s.Z > F(".99")
    assert (s.D_N - s.RHO) * (1 - h) > 3700
    lo, hi = F(1, 3800), F(1, 3700)  # R/r_N
    assert F(".99") / s.D_N > lo
    p = s.ARM / s.D_N
    # p ≤ asin p ≤ p/(1-p²)
    cap = p / (1 - p * p)
    assert cap / (1 - hi) < F(".0002")
    assert (1 - F(".0002") ** 2) * F("1.000001") ** 2 > 1
    assert F("1.001") ** 2 * (1 - h) > 1
    # d bend/d phi between h y and 1.001 h y, y = R/r
    low = h * p * (1 + lo) / 2
    high = h * cap * (1 + hi) * F("1.001") * F("1.000001") / 2
    a, b = F("1.00007963"), F("1.00007965")
    assert a * a * (1 - h) < 1 - h * hi and b * b * (1 - h) > 1 - h * lo
    return dict(
        sender=5,
        receiver=1,
        h=str(h),
        bend_radians=[float(low), float(high)],
        interval_ratio=[str(a), str(b)],
    )


def run():
    receipt, panel, _ = s.c.records()
    order = s.run()
    assert order == json.loads(s.OUT.read_bytes())
    x = json.loads(s.c.checked(s.c.HERE / "row_28/expansion.json", HOME))
    assert x["panel_sha256"] == s.c.PANEL and x["manifest_sha256"] == s.c.PIN
    assert x["receivers"] == panel["offsets"]
    arrivals = [r["arrivals"] for r in x["receipts"]]
    return dict(
        manifest_sha256=s.c.PIN,
        journal_sha256=receipt["journal_file_sha256"],
        panel_sha256=s.c.PANEL,
        home_extract_sha256=HOME,
        receivers=x["receivers"],
        homes=x["receipts"],
        seven_only_prediction=matched(),
        exact=observed(panel, arrivals),
        one_miss=one_miss(panel, arrivals, x["control"]["supplied_coordinates_milli"]),
        measured_bearing=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
