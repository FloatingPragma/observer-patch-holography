"""Tests of continuing the uninterrupted three-report comparison."""

import json
from pathlib import Path

import numpy as np
from ...runner import check
from . import continued as c
from . import outgoing as o
from . import passage as p


def test_replay():
    check(c.read(), json.loads(Path(c.__file__).with_suffix(".json").read_bytes()))


def test_single_layer():
    # Compare J times independent evolution with an explicit triple exchange,
    # including alternatives with incoming order reversed and repeated sites.
    rng = np.random.default_rng(79)
    x, y, z = p.indices()
    at = x + y * (y - 1) // 2
    pair = p.unit(rng.normal(size=19900) + 1j * rng.normal(size=19900))
    single = p.unit(rng.normal(size=p.N) + 1j * rng.normal(size=p.N))
    joint = pair[at] * single[z]
    hit = y - x <= 4
    measured = [
        np.linalg.norm(joint[mask]) ** 2 for mask in (x >= 0, hit, hit & (z - y >= 10))
    ]
    np.testing.assert_allclose(c.rates(pair, single), measured, atol=1e-12, rtol=0)
    for start in (0, 1):
        actual = joint.copy()
        for a, offset, ceiling in ((x, 1, y), (y, y, z), (z, z * (z - 1) // 2, p.N)):
            i = np.flatnonzero((a % 2 == start) & (a + 1 < ceiling))
            j = i + offset if a is x else i + offset[i]
            change = (0.5 + 0.5j) * (actual[i] - actual[j])
            actual[i] -= change
            actual[j] += change
        free = o.rotate(pair, 2, (start,))[at] * o.rotate(single, 1, (start,))[z]
        diff = actual - free
        assert (
            abs(np.linalg.norm(diff) - np.linalg.norm(c.defect(pair, single, start)))
            < 1e-12
        )
        assert np.linalg.norm(diff[(z - y != 1) | (y % 2 != start)]) < 1e-13


def test_separation_and_return():
    for t in json.loads(Path(c.__file__).with_suffix(".json").read_bytes())["trials"]:
        rows = t["stops"]
        assert [r["k"] for r in rows] == list(range(79))
        if t["split"]:
            assert max(r["separated"][1] for r in rows[:41]) < 0.216
            assert rows[40]["direct"][1] < 0.003
        else:
            assert min(r["separated"][0] for r in rows[:41]) > 0.9923
            assert min(r["separated"][0] for r in rows[:61]) > 0.9848
            assert rows[40]["direct"][1] > 0.9984
            assert rows[78]["separated"][0] < 0.57
            assert rows[78]["direct"][1] > 0.94
