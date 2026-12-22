"""Compare first-ready forecasts, signed purchasing capacity and actual payments."""

import json
from copy import deepcopy
from itertools import product
from math import asinh, cosh, log, log1p, prod, sqrt

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event


def transfer(x, direction):
    op = event(x, (0, 6), direction, "reserve")
    rec, _ = x.compare(op, Branch([0, 0]))
    assert rec["outcome"] in ("transferred", "empty_reserve")
    return rec["outcome"] == "transferred"


def drain(x, direction):
    y = deepcopy(x)
    count = 0
    while transfer(y, direction):
        count += 1
    return count


def read(x):
    """Exact branch enumeration for a reserve offer with a fair direction."""
    joint = np.zeros((2, 2, 2))
    paid = np.zeros(2)
    for direction, a, b in product(range(2), repeat=3):
        y = deepcopy(x)
        op = event(y, (0, 6), direction, "reserve")
        rec, replies = y.compare(op, Branch([a, b]))
        assert [r["home"] for r in replies] == [0, 6]
        p = prod(r["probabilities"][i] for r, i in zip(replies, (a, b), strict=True))
        joint[direction, a, b] = p / 2
        if a or b:
            assert rec["outcome"] == "waiting"
            assert rec["before"] == rec["after"]
            assert np.max(abs(y.hands[[0, 6], :3])) < 1e-12
        elif rec["outcome"] == "transferred":
            paid[direction] += p / 2
        else:
            assert rec["outcome"] == "empty_reserve"
    r, s = joint[:, 0, :].sum(), joint[:, :, 0].sum()
    expected = np.outer([r, 1 - r], [s, 1 - s]) / 2
    assert np.max(abs(joint - expected)) < 1e-12
    return 1 / float(r), 1 / float(s), paid


def score(u, v):
    """Expected endpoint rewards, one score per question through first ready."""
    return u - sqrt(u * v), v - sqrt(u * v)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    g = law.graph()

    def start(pair):
        load = np.ones(20, dtype=int)
        load[[0, 6]] = pair
        x = law.ExponentialRepair(load, *g)
        x.hands[:] = np.eye(5)[4]
        x.reserve2[:] = 14
        x.energy2 = x.total()
        x.check()
        return x

    # Calibration on copies. Use actual payability down to the first empty answer.
    ref = start((1, 1))
    capacity = drain(ref, 0)
    u0, v0, _ = read(ref)
    assert capacity == 8 and abs(u0 - v0) < 1e-12
    assert transfer(ref, 0)
    beta = 2 * log(read(ref)[1] / v0)
    assert beta > 0
    approval = 1 / (u0 * v0)
    lower = 0.59

    x = start((1, 1))
    checks = misses = 0
    path = [1] * capacity + [0] * (2 * capacity) + [1] * capacity
    total = 0.0
    panel = {}
    for direction in path:
        u, v, paid = read(x)
        assert min(1 / u, 1 / v) > lower
        assert abs(1 / (u * v) - approval) < 1e-12
        a, b = score(u, v)
        total += a + b
        d = asinh((a - b) / (2 * u0)) / beta
        n = round(2 * d)
        assert abs(2 * d - n) < 1e-11
        if n not in panel:
            forecast = [capacity + n, capacity - n]
            assert [drain(x, k) for k in (0, 1)] == forecast
            funded = np.array(forecast) > 0
            assert np.max(abs(paid - funded * approval / 2)) < 1e-12
            misses += int(sum(funded != funded[::-1]))
            p = u / (u + v)
            gain = None
            if all(funded):
                # The actual payer on a fresh fair-direction offer, given payment.
                points = np.array([1 - sqrt((1 - p) / p), 1 - sqrt(p / (1 - p))])
                gain = float(paid @ points / paid.sum())
                assert abs(gain - (1 - cosh(beta * d))) < 1e-12
                assert n == 0 or gain < 0
                checks += 1
            panel[n] = dict(
                tilt=n / 2,
                forecast=p,
                owner_gain=a + b,
                payer_gain=gain,
                available_halves=forecast,
            )
        assert transfer(x, direction)

    u, v, _ = read(x)
    work = -log(u * v / (u0 * v0)) / beta
    assert abs(work) < 1e-11 and total > 0
    assert abs(u - u0) + abs(v - v0) < 1e-12
    assert len(panel) == 17 and checks == 15 and misses == 4

    eps = 1e-4
    slope_error = -4 * log1p(-eps / lower)
    arg_error = eps * (1 + 1 / lower) / (lower - eps)
    assert slope_error < beta
    tilt_error = (arg_error + 4 * slope_error) / (beta - slope_error)
    assert tilt_error < 0.052

    # A zero owner gain at both ends of two opposite nonzero work readings.
    bills = {}
    for kind, pair, outputs, cost in (
        ("odd", (2, 1), [0, 4], 1),
        ("strict", (2, 0), [0, 0, 4, 4], -1),
    ):
        y = start(pair)
        u, v, _ = read(y)
        op = event(y, (0, 6), 0)
        rec, _ = y.compare(op, Branch([0, 0] + outputs))
        assert rec["outcome"] == kind
        s, t, _ = read(y)
        assert abs(u - v) + abs(s - t) < 1e-12
        price = -log(s * t / (u * v)) / beta
        assert abs(price - cost) < 1e-11
        bills[kind] = round(price)
    return dict(
        slope=beta,
        price_pairs=len(panel),
        loop_transfers=len(path),
        loop_gain=total,
        loop_work=round(work),
        paired_approval=approval,
        payer_gain=panel[7]["payer_gain"],
        payer_checks=checks,
        funding_checks=2 * len(panel),
        missed_reversal=misses,
        tilt_error=tilt_error,
        equal_price_bills=bills,
        panel=[panel[n] for n in sorted(panel)],
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
