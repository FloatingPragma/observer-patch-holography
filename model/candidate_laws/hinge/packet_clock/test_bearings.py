"""Directional response, angular inversion, and controls on individual settled openings."""

from fractions import Fraction as Q
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from . import bearings
from .azimuth import ORDERS, bearing, frame, shapes
from .blind_ranges import responses
from .registration import steps


def test_signed_profiles():
    observed = bearings.collect()
    assert observed == json.loads(Path(__file__).with_name("bearings.json").read_text())
    c = observed["calibration"]
    assert c["local"] == [1] * 19 and len(c["shared"]) == 1
    t = observed["test"]["scores"]
    assert t["withheld_right"] == t["withheld"] == 304
    assert t["anchor_right"] == t["anchor"] == 57
    assert t["scalar_match"] == 361 and t["swapped_match"] == 35
    assert t["eligible"] == t["known_parity"] == t["both_parities"] == 270
    assert not (t["ambiguous"] or t["wrong"] or t["short_accept"])
    assert observed["aliases"]["scores"] == dict(vectors=16, resolved=8, same_sum=8)


def restore(data):
    # The first four entries can be any quiet history annihilated by the filter.
    x = np.arange((len(data) + 4) * 3, dtype=object).reshape(-1, 3)
    for i, y in enumerate(data, 4):
        x[i] = y + 12 * x[i - 1] - 70 * x[i - 2] + 972 * x[i - 3] - 6561 * x[i - 4]
    return x


def test_all_108_displacements_and_all_local_frames():
    scalar = responses()
    normal = {}
    for d in product(range(-6, 7), repeat=2):
        n = steps(d)
        if not 3 <= n <= 6:
            continue
        a, b = d
        for offset, order in product((0, 1), ORDERS):
            starts = frame(offset, order)
            y = shapes(d)[:, list(starts)]
            assert tuple(y[:10].sum(axis=1)) == scalar[a * a + a * b + b * b]
            x = restore(y)
            assert bearing(-11 * x[: 2 * n + 2], starts) == d
            assert bearing(x[: 2 * n + 1], starts) is None
        w = shapes(d)[2 * n - 5 : 2 * n - 2, [0, 2, 4]]
        normal[d] = tuple(Q(v, sum(w[0])) for v in w.ravel())
    assert len(normal) == 108
    assert max(max(map(abs, a)) for a in normal.values()) == 1584
    assert (
        min(
            max(abs(x - y) for x, y in zip(a, b))
            for a, b in combinations(normal.values(), 2)
        )
        == 8
    )
    assert bearing(np.zeros((14, 3), dtype=object), (0, 2, 4)) is None
