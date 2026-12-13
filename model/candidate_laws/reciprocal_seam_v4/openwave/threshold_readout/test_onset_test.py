"""Check the sharp preparations, completeness, independent transfer and errors."""

import json
from pathlib import Path

import numpy as np

from . import onset_test as t

DATA = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())
BASE, ALT = DATA["registered"], DATA["step"]


def test_replay_and_support():
    t.verify(t.read(), DATA)
    s, ids, d, _ = t.p.setup()
    # Enumerate every first-count orbit under the disjoint exchanges.
    gaps = set()
    for a, b in zip(*np.where(ids >= 0), strict=True):
        i = ids[a, b]
        orbit = {i}
        for k in s.layers[0]:
            orbit |= {s.swaps[k, j] for j in orbit}
        lengths = sorted(set(d[list(orbit)]))
        if len(orbit) <= 2:
            assert len({x > 8 for x in lengths}) == 1
            if len(lengths) == 2:
                gaps.add(lengths[0])
        if (a, b) in t.STARTS:
            assert lengths == list(range(min(lengths), max(lengths) + 1))
            assert d[i] == (lengths[-1] if a == 2 else lengths[0])
    assert gaps == {1, 2, 5, 6, 9, 10}
    assert BASE["local"][:8] == ALT["local"][:8]
    assert ALT["local"][-1][-1] - BASE["local"][-1][-1] > 0.0016 * t.p.UNIT


def test_recovery_and_held_transfers():
    g = np.arcsin(np.sqrt(DATA["swap"] / t.p.UNIT))
    for row, shift in ((BASE, 0), (ALT, 1 / 144)):
        a, b = t.system(row["local"])
        # Strict row dominance after reordering, giving the inverse bound.
        margin = 2 * np.max(abs(a), axis=1) - abs(a).sum(axis=1)
        assert len(set(np.argmax(abs(a), axis=1))) == 10
        assert min(margin) > 1 / 2.001
        x = np.linalg.solve(a, b)
        expected = np.full(10, 1 / 36)
        expected[7] += shift
        np.testing.assert_allclose(g * x, expected, atol=4e-10, rtol=0)
        assert max(abs(x)) < 0.045
        np.testing.assert_allclose(
            t.forecast(x, g), np.array(row["transfer"]) / t.p.UNIT, atol=2e-10, rtol=0
        )
    earlier = json.loads(Path(t.p.__file__).with_suffix(".json").read_bytes())
    assert earlier["registered"]["transfer_and_miss"]["full"][:3] == BASE["transfer"]
    assert (
        np.min(abs(np.subtract(ALT["transfer"], BASE["transfer"]))) > 2.1e-6 * t.p.UNIT
    )


def test_error_budget():
    eps = 1e-5
    assert 2.001 * (4 + 3 * 0.045) / (1 - 2.001 * 3 * eps) < 8.28
    assert 0.786 * 8.28 + 1.1 * 0.045 < 6.57
    assert 2 * (10 * 6.57 + 6 * 1.1) + 1 < 146
    assert 2 * 146 * 1e-9 < 2.1e-6


def test_long_contact_aliases():
    eps = 1e-5
    assert DATA["swap"] == t.p.UNIT // 2
    assert np.arcsin(2 * eps) / 2 < 1.1 * eps
    p, odd = np.array(BASE["local"][0]) / t.p.UNIT
    lo, hi = ((1 - 2 * (odd + e)) / (p + e) for e in (eps, -eps))
    assert 0.000155 < np.hypot(1, lo / 2) - 1 < np.hypot(1, hi / 2) - 1 < 0.000158
    assert (
        0.5
        < (p - eps) * (1 + 0.000155) ** 2
        < (p + eps) * (1 + 0.000158) ** 2
        < 0.50014
    )
    assert (3 * np.pi / 4 - 1.1 * eps) * 0.000155 - 1.1 * eps > 0.00035
    assert 4000 * 0.000158 + 1.1 * eps < np.pi / 4
    assert np.sin(2 * 0.00035) / 2 > 0.00034
