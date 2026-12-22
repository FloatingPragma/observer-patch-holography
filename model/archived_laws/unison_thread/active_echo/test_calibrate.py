"""Direct per-visit clock programs from the eight sealed echo extracts."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from . import calibrate

HERE = Path(__file__).parent
SAVED = json.loads((HERE / "calibration.json").read_bytes())


def contacts(key):
    """Recover original sends and final receipts, including all retry time."""
    guard = key.startswith("178")
    view = HERE / ("guard_view" if guard else "view")
    case = json.loads((view / "manifest.json").read_bytes())["cases"][key]
    file = view / (key + ".npz")
    assert sha256(file.read_bytes()).hexdigest() == case["file"]
    assert {s["receiver"] for s in case["seals"]} == {0, 6, 79}
    assert len({s["active_sha256"] for s in case["seals"]}) == 1
    stop = case["controlled"]
    with np.load(file) as data:
        words = data["word"][:stop]
        labels = data["lab"][:stop]
    old, new = words // 27, words // 3 % 3

    def times(h, entering, ports):
        changed = old[:, h] != new[:, h]
        assert (changed.sum(axis=1) <= 1).all()
        selected = (
            changed & ((old[:, h] == 1) == entering) & np.isin(labels[:, h], ports)
        )
        return np.flatnonzero(selected.any(1)).tolist()

    a = times(0, False, [3, 16])
    r = times(6, True, [9, 20])
    s = times(6, False, [7])
    u = times(0, True, [4])
    assert len(u) == len(r) == (192 if guard else 48)
    # Keep the first departure after each previous receipt at that endpoint.
    events = []
    for i, (receive, finish) in enumerate(zip(r, u, strict=True)):
        launch = next(t for t in a if not i or t > u[i - 1])
        send = next(t for t in s if t > receive)
        assert launch <= receive < send <= finish
        events.append((launch + 1, receive + 1, send + 1, finish + 1))
    archive = json.loads(
        (HERE / ("guard.json" if guard else "results.json")).read_bytes()
    )
    assert events == [
        (x["start"], x["reply"]["receive"], x["reply"]["send"], x["stop"])
        for x in archive[key]["cycles"]
    ]
    return events


def programme(events):
    """Variables p, h, D, epsilon, L plus four encounter times per exchange.
    Each encounter may occur anywhere inside its own closed write interval.
    """
    p, h, d, e, floor = range(5)
    n = 5 + 4 * len(events)
    bounds = [(0, None)] * n
    bounds[h] = (None, None)
    rows, cols, values, limits = [], [], [], []

    def le(limit, *terms):
        for i, coefficient in terms:
            rows.append(len(limits))
            cols.append(i)
            values.append(coefficient)
        limits.append(limit)

    for i, (a, r, s, u) in enumerate(events):
        start, receive, send, end = range(5 + 4 * i, 9 + 4 * i)
        bounds[start] = (a - 1, a)
        bounds[end] = (u - 1, u)
        for contact, label in ((receive, r), (send, s)):
            bounds[contact] = (None, None)
            le(0, (contact, 1), (p, -label), (h, -1))
            le(0, (contact, -1), (p, label - 1), (h, 1))
        if i:
            le(0, (start - 1, 1), (start, -1))
        le(0, (receive, 1), (send, -1))
        for left, right in ((start, receive), (send, end)):
            le(0, (left, 1), (right, -1), (floor, 1))
            le(0, (right, 1), (left, -1), (d, -1), (e, -1))
            le(0, (left, 1), (right, -1), (d, 1), (e, -1))
    constraints = coo_matrix((values, (rows, cols)), shape=(len(limits), n)).tocsr()

    def solve(which, sign=1, rate=None):
        fixed = bounds.copy()
        if rate is not None:
            fixed[p] = (float(rate), float(rate))
        objective = np.zeros(n)
        objective[which] = sign
        return linprog(
            objective, A_ub=constraints, b_ub=limits, bounds=fixed, method="highs"
        )

    return solve


def exact_witness(events, row):
    """At the stated rational rate and offset every leg intersects both bands."""
    p, h, L, d, e = [
        Q(row[k])
        for k in (
            "rate",
            "offset",
            "max_lower_bound",
            "distance_for_best_fit",
            "smallest_error",
        )
    ]
    assert p > 0 and min(L, d, e) >= 0
    for a, r, s, u in events:
        for lo, hi in (
            (h + p * (r - 1) - a, h + p * r - (a - 1)),
            (u - 1 - h - p * s, u - h - p * (s - 1)),
        ):
            assert max(lo, L, d - e) <= min(hi, d + e)


def exact_support(events, row):
    """Check that the named raw cycles certify optimality over real rates."""
    lo, hi = Q(row["p_min"]), Q(row["p_max"])
    for p in (lo, hi):
        assert max(a - 1 - p * r for a, r, _, _ in events) == min(
            u - p * (s - 1) for _, _, s, u in events
        )
    for kind, point, value in (
        ("endpoints", None, 0),
        (
            "floor_witness",
            "largest_common_floor",
            -2 * Q(row["largest_common_floor"]["max_lower_bound"]),
        ),
        ("fit_witness", "best_fit", 2 * Q(row["best_fit"]["smallest_error"])),
    ):
        slopes = []
        for m, b, i, j in row[kind]:
            a, r, s, u = events[i]
            v, w, x, y = events[j]
            if kind == "fit_witness":
                # Within either direction, the longest required duration
                # minus the shortest permitted one cannot exceed 2 epsilon.
                assert (m, b) in ((r - 1 - w, v - a - 1), (x - 1 - s, u - y - 1))
            else:
                assert (m, b) == (x - 1 - r, a - y - 1)
            p = Q(row[point]["rate"]) if point else (lo if m < 0 else hi)
            assert lo <= p <= hi and m * p + b == value
            slopes.append(m)
        # A nonpositive active slope rules out improvement to the left,
        # and a nonnegative one to the right, unless at an endpoint.
        if point:
            assert (p == lo or min(slopes) <= 0) and (p == hi or max(slopes) >= 0)
        else:
            assert min(slopes) < 0 < max(slopes)


def test_receipt():
    assert len(SAVED) == 8
    assert calibrate.report() == SAVED


@pytest.mark.parametrize("key", SAVED)
def test_all_legs(key):
    row = SAVED[key]
    events = contacts(key)
    exact_support(events, row)
    assert row["n"] == len(events)
    solve = programme(events)
    for name in ("unit", "largest_common_floor", "best_fit"):
        exact_witness(events, row[name])
    for variable, direction, rate, expected in [
        (0, 1, None, row["p_min"]),
        (0, -1, None, row["p_max"]),
        (4, -1, None, row["largest_common_floor"]["max_lower_bound"]),
        (4, -1, 1, row["unit"]["max_lower_bound"]),
        (3, 1, None, row["best_fit"]["smallest_error"]),
        (3, 1, 1, row["unit"]["smallest_error"]),
    ]:
        result = solve(variable, direction, rate)
        assert result.success
        assert abs(result.x[variable] - float(Q(expected))) < 1e-8
    for target in [Q(170, 171), Q(172, 171)]:
        result = solve(3, rate=target)
        assert result.status == (0 if row["feasible"][str(target)] else 2)
