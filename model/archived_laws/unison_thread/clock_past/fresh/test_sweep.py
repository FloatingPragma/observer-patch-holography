"""Independent audit of traveller clocks. No successor graph or stored order input."""

from itertools import combinations
import json
from math import isclose, sqrt

import numpy as np

from . import packet
from .. import order


def sweep(schedule, axis, traveller, n):
    """Flood endpoint extrema from the axis, in each direction independently."""
    edges, levels = schedule
    steps = len(levels)
    past = np.zeros(n, int)
    future = np.full(n, steps + 1, int)
    out = np.zeros((steps, 2), int)
    for k, layers in enumerate(levels):
        # A close k is injected before the contacts of the following write.
        past[axis] = k
        for batch in layers:
            a, b = edges[batch].T
            past[a] = past[b] = np.maximum(past[a], past[b])
        out[k, 0] = past[traveller]
    for k in reversed(range(steps)):
        # The traveller's close comes after the current three contacts.
        out[k, 1] = future[traveller]
        future[axis] = k + 1
        for batch in reversed(levels[k]):
            a, b = edges[batch].T
            future[a] = future[b] = np.minimum(future[a], future[b])
    return out


def check_pairs(brackets, sign, sharp, expected):
    # Compare rational squared ratios via integer cross-products.
    points = [
        (k + 1, p, f)
        for k, (p, f) in enumerate(brackets.tolist())
        if p > 0 and f <= len(sign) and (not sharp or sign[k])
    ]
    count = strict = ties = 0
    best = slack_max = None
    for (i, p, f), (j, q, g) in combinations(points, 2):
        a, b = q - p + 1, g - f + 1
        assert min(a, b) > 0
        num, den = a * b, (j - i) ** 2
        count += 1
        strict += num < den
        ties += num == den
        if best is None or num * best[1] < best[0] * den:
            best = (num, den, i, j)
        # Solve (a+2e)(b+2e)=den by rationalizing the positive root.
        slack = (den - num) / (sqrt((a - b) ** 2 + 4 * den) + a + b)
        if slack_max is None or slack > slack_max[0]:
            slack_max = (slack, i, j)
    assert [count, strict, ties] == [expected[k] for k in ("pairs", "strict", "ties")]
    top = expected["tightest"]
    num, den, i, j = best
    assert [i, j] == top["writes"] and num == top["upper_squared"]
    assert top["ticks"] ** 2 == den
    assert isclose(sqrt(num / den), top["upper_per_tick"], rel_tol=1e-12)
    assert top["bounds"] == brackets[[i - 1, j - 1]].tolist()
    assert top["signs"] == sign[[i - 1, j - 1]].tolist()
    assert isclose(
        slack_max[0], expected["largest_slack"]["optical_slack"], abs_tol=1e-11
    )


def test_both_axes():
    info, data = packet.load()
    schedule = order.earliest(info, data["labels"])
    t, n = data["sign"].shape
    assert (t, n) == (443, 1280)
    rows = json.loads((packet.HERE / "ticks.json").read_bytes())
    results = {}
    for axis, b in ((0, 1279), (1279, 0)):
        pf = sweep(schedule, axis, b, n)
        results[axis] = pf
        (entry,) = [r for r in rows if (r["axis"], r["traveller"]) == (axis, b)]
        np.testing.assert_array_equal(pf, entry["intervals"])
        for label in ("all", "hands"):
            check_pairs(pf, data["sign"][:, b], label == "hands", entry[label])
    # The two independently swept chains encode the same binary relation.
    labels = np.arange(1, t + 1)
    for a, b in ((0, 1279), (1279, 0)):
        np.testing.assert_array_equal(
            labels[:, None] <= results[a][:, 0],
            labels[None, :] >= results[b][:, 1, None],
        )
    assert results[0][66:69].tolist() == [[58, 79]] * 3
    assert results[0][[17, 31]].tolist() == [[10, 30], [21, 42]]
    assert results[1279][[25, 28]].tolist() == [[16, 36], [17, 37]]
