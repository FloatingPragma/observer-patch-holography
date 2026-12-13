"""Test delayed return bounds, a fixed interference filter and a flat control."""

from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from . import return_phase as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
SCALE = 4 * 10**14
ERR = SCALE // 20_000_000  # 5e-8 per returned joint event


def test_delayed_operator():
    assert m.read() == DATA and DATA["unit"] == SCALE
    x, y = (u.reshape(-1, 22).astype(object) for u in m.moments())
    assert x.shape == y.shape == (440, 22)
    a, b = x.T @ x + y.T @ y, x.T @ y - y.T @ x
    for _ in range(4):
        a, b = a @ a - b @ b, a @ b + b @ a
    assert b.trace() == 0 and a.trace() < (4671 * 10**9) ** 16
    # Stacked matrix norm including 3e-7 complex entry errors.
    assert Q(2162, 10000) ** 2 > Q(4671, 100000)
    assert (Q(2162, 10000) + Q(3 * 100, 10**7)) ** 2 < Q(47, 1000)
    assert 440 * 22 < 100**2
    # Best success including the flag with and without bypass.
    assert Q(5, 8) + Q(47, 1000) == Q(672, 1000)
    assert Q(1, 2) + Q(1461 - 616 + 94, 4000) < Q(735, 1000)


def test_precision():
    x, y = m.moments()
    for j, k in [(0, [3, 11, 12, 20]), (5, [19, 6]), (6, [3, 11, 12, 20, 19, 6])]:
        for t in k:
            a, b = x[t - 1, :, j], y[t - 1, :, j]
            assert a @ a + b @ b < 160000**2
    d = Q(3 * 5, 10**7)  # sqrt(22) < 5
    assert d * (Q(32, 1000) + d) < Q(ERR, SCALE)


def identify(full, back, sign, target):
    # Equal priors before selection. Score two successes on actual returns.
    hit = back[0, sign] + back[1, 1 - sign]
    assert (hit - 2 * ERR) * 1000 > target * back.sum()
    # Best assignment of all four outcomes (port, flag), including misses.
    bank = np.c_[back, full - back]
    assert (bank >= 0).all() and np.all(bank.sum(1) == SCALE)
    # 5e-8 per joint return and 1.5e-7 per miss including total-rate error.
    assert abs(bank[1] - bank[0]).sum() + 16 * ERR < SCALE // 625


def test_delayed_fringe():
    phases = []
    for row, sign in zip(DATA["interference"], [1, 0], strict=True):
        fr = np.array([row["rates"][k] for k in ("N_A", "S")])
        assert (fr[:, 0::2].sum(1)[:, 1] + fr[:, 1::2].sum(1)[:, 1] > 0).all()
        total, joint = fr.transpose(2, 0, 1)
        assert (joint[:, :2].sum(1) == joint[:, 2:].sum(1)).all()
        assert (total[:, 0::2] + total[:, 1::2] == SCALE).all()
        identify(total[:, :2], joint[:, :2], sign, 680)
        assert (joint[:, :2].sum(1) + 2 * ERR < SCALE * 11 // 100000).all()
        z = (joint[:, 0] - joint[:, 1] + 1j * (joint[:, 2] - joint[:, 3])) / SCALE
        x, y = m.moments()
        t = row["wait"] - 1
        a = (x + 1j * y)[:, :, [0, 6]] / m.UNIT
        expected = (a[t].conj() * a[t + 8]).sum(0)
        np.testing.assert_allclose(z, expected, atol=1e-18, rtol=0)
        assert min(abs(z)) > 2.5e-5
        phases.append(z[0] * z[1].conj())
    assert abs(np.angle(phases[0] / phases[1])) > 0.315
    assert 4 * np.arcsin(1.5e-7 / 2.5e-5) < 0.025


def test_fair_coin():
    back = np.array([DATA["flat_returns"][k] for k in ("P_C", "S")])
    identify(np.full_like(back, SCALE // 2), back, 0, 757)
