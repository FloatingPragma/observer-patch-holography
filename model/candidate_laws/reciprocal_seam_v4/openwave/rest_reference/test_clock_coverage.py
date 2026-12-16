"""Observer 0 coverage, independent order bounds and decision power."""

import json
from math import sqrt

from scipy.stats import binom

from . import clock_coverage as c


def test_same_launch_reports_and_scope():
    data = json.loads(c.OUT.read_bytes())
    assert c.summarize(data) == data["comparison"]
    assert len(data["reports"]) == 72
    assert [
        sum(r is not None for r in v)
        for v in zip(*data["reports"].values(), strict=True)
    ] == [72] * 4 + [8] * 3
    assert all(sum(r["initial"]) > 1 for r in c.joined(data))
    assert [
        (r["group"], r["entry"]) for r in c.joined(data) if r["centre_all_budget"] >= 0
    ] == [(5, 21352)]
    x = c.guides()[5, 21352]
    assert x[4] == 1596140505 and x[7] == 1596140509
    assert [data["reports"][str(k)][0] for k in x] == [
        [2576 - i, 2, load] for i, load in enumerate([2, 2, 0, 0, 1, 1, 2, 0])
    ]
    assert [data["reports"][str(k)][4][0] for k in x] == list(range(4996, 4988, -1))


def test_dependency_deadlines():
    data = json.loads(c.OUT.read_bytes())
    h = data["horizons"]
    paths = [[data["reports"][str(k)] for k in path] for path in c.guides().values()]
    candidate = []
    for rows in paths:
        last = max(r[0][0] for r in rows)
        if last + min(r[0][0] for r in rows) * 2 <= h[0]:
            candidate.append(rows)
    assert len(candidate) == 1
    rows = candidate[0]
    # Observer 0 first learns all addresses, then addresses every holder.
    start = max(r[0][0] for r in rows) * 2
    assert start == 5152
    assert all(start + 4800 + r[0][0] <= h[0] for r in rows)
    end = rows[7]
    for start_at, panel, cap in (
        (start, [0], 2077),
        (start, range(7), 32),
        (0, range(7), 1749),
    ):

        def fits(n):
            return all(start_at + 3 * n + end[j][0] <= h[j] for j in panel)

        assert fits(cap) and not fits(cap + 1)


def test_direct_rates_and_blind_detector():
    data = json.loads(c.OUT.read_bytes())
    z = data["comparison"]["ceilings_1e12"]
    a, b = c.rates()
    assert abs(float(a["forecast_rad_per_sweep"])) < 1e-12
    assert float(b["forecast_rad_per_sweep"]) > 0.01664
    # Independent tail sums at the conservative rates.
    for key, value in (
        ("miss_balanced", binom.cdf(198, 1600, 0.14028)),
        ("miss_insert", binom.sf(198, 1600, 0.10886)),
    ):
        assert abs(value - z[key] / 1e12) < 1.1e-12 and value < 0.03
    assert (1 + sqrt(13952 * z["middle_cost_per_write"] / 1e12)) / 2 < 0.50136
    assert (1 + sqrt(32 * z["endpoint_cost_per_three"] / 1e12)) / 2 < 0.644
    # Recompute each tested rate from the two independently stored receipts.
    for row, period in zip((a, b), (4, 6), strict=True):
        menu = json.loads(c.OUT.with_name("sharp_return.json").read_bytes())["menu"]
        m = next(q for q in menu if q["n"] == period and q["strength"] == 3)
        for j, p in enumerate(m["returns"], start=1):
            assert abs(p - float(row[f"return_{j}"])) < 1e-12
        trials = json.loads(c.OUT.with_name("wait_meter.json").read_bytes())["tests"]
        v = next(
            q
            for q in trials
            if q["group"] == 5 and q["entry"] == 21352 and q["key"] == row["profile"]
        )
        assert abs(v["right"] - float(row["right_return_3"])) < 1e-12
