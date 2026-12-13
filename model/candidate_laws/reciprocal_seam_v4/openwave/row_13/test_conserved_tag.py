"""Check one-sweep amplitudes, timing, support and analytic gap margins."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from . import conserved_tag as c

D = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_receipt():
    c.verify(c.read(), D)
    assert D["phase"] == 1.8 and c.p.UNIT % D["unit"] == 0
    for name, upper, limit in (
        ("prepared", False, 969400),
        ("unfiltered", True, 901000),
        ("projected", True, 590000),
    ):
        rates = np.array(D[name]) * (c.p.UNIT // D["unit"])
        c.p.verify(rates, upper, limit)


def test_each_cyclic_sweep_and_carried_tags():
    data, launch = c.p.layout()
    step = c.p.advance(data)
    v = launch.astype(complex)
    # Nonstationary inputs, aligned copies separated by one sweep.
    w = v.copy()
    for j in range(4):
        step(w, j)
    r = v.conj().T @ w
    for j in range(8):
        step(v, j)
        step(w, j + 4)
        np.testing.assert_allclose(v.conj().T @ w, r, atol=1e-13, rtol=0)


def test_stay_and_overlap_bounds():
    # 3.14159 < pi < 3.14160, sin(x)/x decreases here.
    z = F(314160, 400000) ** 2 + F(27, 216) ** 2
    assert z < 1
    stay = 1 - F(314159, 400000) ** 2 * (1 - z / 6 + z * z / 120 - z**3 / 5040) ** 2
    assert stay < F(503, 1000) < F(71, 100) ** 2
    t = F(71, 100)
    assert t + (1 - t) * (1 + stay) / 2 < F(929, 1000)
    a = F(9388, 10000)
    assert 2 * a - 1 == F(8776, 10000)
    for b, upper in [
        (F(503, 1000), F(885, 1000)),
        (t, F(955, 1000)),
        (F(929, 1000), F(99982, 100000)),
    ]:
        rad = 2 * upper - 1 - a * b
        assert rad > 0 and rad**2 > (1 - a * a) * (1 - b * b)


def test_gap_and_shield_cases():
    w, _, _, cuts = c.p.e.m.sector(12)[0]
    q = np.diff(cuts, axis=1, prepend=0)
    assert np.max(abs(cuts)) == 6
    for i in range(11):
        u, v = q[:, i], q[:, i + 1]
        x = cuts[:, i]
        assert max(abs(((x + v - u) ** 2 - x**2)[(u == 0) | (v == 0)])) <= 27
    for i in range(4, 7):
        gap = (cuts[:, i] == 0) & (q[:, i] == 0) & (q[:, i + 1] == 0)
        assert gap.any()
        shield = gap & (q[:, i - 1] == 0) & (q[:, i + 2] == 0)
        if i == 5:
            assert shield.any()
            assert np.all(q[shield][:, [3, 8]] != 0)
        else:
            assert not shield.any()
    borders = np.count_nonzero(np.diff(w == 0, axis=1), axis=1)
    assert borders.min() == 1
    assert np.all(
        (w[borders == 1, :2] == 0).all(1) | (w[borders == 1, -2:] == 0).all(1)
    )
