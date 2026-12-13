"""Check the complete split span and independently propagate the two-port instrument."""

import json
from math import acos, sin
from pathlib import Path

import numpy as np

from . import whole_release as s

DATA = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())


def test_witness():
    s.verify(s.read(), DATA)
    assert DATA["unit"] == s.p.UNIT == 10**9
    # Integer reconstruction including 1e-6 allowance per binary frequency.
    s.p.verify(np.array(DATA["unfiltered"]), False, 971500)
    s.p.verify(np.array(DATA["filtered"]), False, 980200)
    assert DATA["fixed_ceiling"] == 0.9151 and DATA["union_ceiling"] == 0.9591
    s.p.verify(np.array(DATA["fourth"]), False, 980700)
    assert DATA["shifted_ceiling"] == 0.9608
    assert DATA["coherent_control"] > 0.958
    for a, b, limit in (
        (0.9614, 0.9608, 0.0000011),
        (0.943, 0.9151, 0.0014),
        (0.9604, 0.9151, 0.0043),
        (0.9604, 0.9591, 0.000005),
    ):
        assert sin((acos(b) - acos(a)) / 2) ** 2 > limit
    # A zero or negative pivot must be detected.
    with np.testing.assert_raises(np.linalg.LinAlgError):
        s.factor(np.diag([0.1, -1e-9]))


def test_full_calendar():
    # Test the signed sparse compression against the actual native exchanges
    # including the last bridge on a superposition across the allowed cuts.
    data, _ = s.p.layout()
    mask = s.divisions(data[0])
    np.testing.assert_array_equal(mask.sum(0), DATA["fixed_sizes"])
    union = mask.any(axis=1)
    assert union.sum() == DATA["union_size"] == 7920
    np.testing.assert_array_equal(
        mask, (np.cumsum(data[0] == 1, axis=1)[:, 3:8] == 3) & (data[3][:, 3:8] == 0)
    )
    # Include extremal orders and at least one representative of each cut set.
    _, ix = np.unique(mask[union], axis=0, return_index=True)
    rng = np.random.default_rng(9)
    test = np.zeros_like(union)
    test[np.flatnonzero(union)[ix]] = True
    test[rng.choice(np.flatnonzero(union), 64, replace=False)] = True
    z = rng.normal(size=test.sum()) + 1j * rng.normal(size=test.sum())
    z /= np.linalg.norm(z)
    lift = s.columns(data, test)
    step = s.p.advance(data)
    # Reversing order and reflecting seats sends origins 0,1 to 3,2.
    w, stride, codes, _ = data
    reversed_ix = codes.searchsorted(w[test, ::-1] @ stride)
    assert union[reversed_ix].all()
    flipped = np.zeros_like(test)
    flipped[reversed_ix] = True
    order = np.argsort(np.argsort(reversed_ix))
    for j in range(2):
        x = (lift @ z).reshape(-1, 1).copy()
        for n in range(4):
            step(x, n + j)
        check = np.exp(1j * s.ANGLE) * (lift.T @ x[:, 0])
        u = s.score(data, test, origin=j)
        np.testing.assert_allclose(u @ z, check, atol=1e-13, rtol=0)
        mirror = s.score(data, flipped, origin=3 - j)
        np.testing.assert_allclose(
            mirror.toarray()[np.ix_(order, order)], u.T.toarray(), atol=1e-13, rtol=0
        )
