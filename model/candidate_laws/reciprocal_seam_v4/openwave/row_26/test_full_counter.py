"""Independent two-sweep word evolution on every column of a full end."""

from fractions import Fraction as Q
import json

import numpy as np
import pytest

from . import full_counter as c
from . import nested_screen as n


@pytest.mark.parametrize("group", n.REGIONS)
def test_all_amplitudes(group):
    words = n.basis()[1]
    digits = 3 ** np.arange(8, -1, -1)
    codes = words @ digits
    count = (words[:, list(map(n.LABELS.index, group))] == 2).sum(axis=1)
    eye = np.eye(20, dtype=int)
    start = np.zeros((1680, 20), dtype=int)
    start[count == 3] = eye

    def sweep(a, b):
        # Each turn contributes I+iS. Eight together have denominator 16.
        for link in ("DG", "GH", "GI", "BC", "CD", "BF", "DE", "AB"):
            i, j = map(n.LABELS.index, link)
            shift = (words[:, j] - words[:, i]) * (digits[i] - digits[j])
            swap = np.searchsorted(codes, codes + shift)
            a, b = a - b[swap], b + a[swap]
        return a, b

    a, b = sweep(start, 0 * start)
    assert not np.any(a[count < 2]) and not np.any(b[count < 2])
    re, im = c.exterior(group)
    law = c.monitored(group)
    for middle, phase in ((2, 0), (3, 0), (None, 1), (None, -1)):
        keep = (count[:, None] == middle) if middle else 1
        if phase == -1:
            keep = (-1) ** count[:, None]
        r, s = sweep(a * keep, b * keep)
        for last in range(4):
            x, y = r[count == last], s[count == last]
            scalar = sum(
                p for (k, j), p in law.items() if j == last and middle in (k, None)
            )
            correction = phase * {2: -1024, 3: 1024}.get(last, 0)
            target = int(scalar * 65536) * eye
            assert np.array_equal(x.T @ x + y.T @ y, target + correction * re)
            assert np.array_equal(x.T @ y - y.T @ x, correction * im)


def test_fixed_local_inputs_and_distinct_returns():
    data = c.report()
    assert json.loads(c.OUT.read_text()) == json.loads(json.dumps(data, default=str))
    hidden, _ = c.sources()["fixed_ends"]
    for group, row in data["regions"].items():
        i, j, k = group
        x, y, z = n.swap(i + j), n.swap(j + k), n.swap(k + i)
        for op in (n.EYE, x, y, z, x @ y, y @ x):
            assert n.read(hidden, op) == (0, 0)
        trigger = row["trigger_and_interference"]
        assert trigger["reference"][0] == Q(1, 27)
        assert trigger["fixed_ends"][0] == 0
        lo, hi = row["unmonitored_low_high"]["fixed_ends"]
        assert Q(4, 100000) < hi - lo < Q(6, 100000)
        lo, hi = row["unmonitored_low_high"]["cosine1"]
        assert lo - hi > Q(7, 10000)
