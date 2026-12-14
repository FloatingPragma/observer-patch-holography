"""Direct replay and integer checks of the six-address work calibration."""

import json
from math import pi

import numpy as np
from sympy import Matrix

from . import tree_work as m
from .history_check import compare


def test_colour_trials_and_entropy():
    data = json.loads(m.OUT.read_bytes())
    compare(
        m.read(),
        data,
        (
            "idle",
            "uniform_site",
            "repeat",
            "first_work",
            "pooled_odd",
            "delta_per_sweep",
            "entropy_slope",
            "finite_entropy_change",
        ),
    )
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    np.testing.assert_allclose(
        sum(np.kron(x, x) for x in m.settings()), np.eye(9) + swap, atol=2e-14
    )
    s, p, a = m.reference()
    assert m.ANG == pi / 6
    base = np.array([(1 - p) / 6] * 6 + [p / 3] * 3)
    out = np.asarray(data["uniform_site"]) / m.UNIT
    np.testing.assert_allclose(
        np.asarray(data["idle"]) / m.UNIT, base, atol=6e-11, rtol=0
    )
    np.testing.assert_allclose(out[:, 6:].sum(1), p + a / 6, atol=2e-10, rtol=0)
    np.testing.assert_allclose(
        np.asarray(data["first_work"]) / m.UNIT, pi * a / 4, atol=6e-11, rtol=0
    )
    np.testing.assert_allclose(
        np.asarray(data["entropy_slope"]) / m.UNIT, s * a / 6, atol=6e-11, rtol=0
    )
    kl = np.sum(out * np.log(out / base), axis=-1)
    assert np.min(kl) > 1.8e-5
    np.testing.assert_allclose(
        np.asarray(data["finite_entropy_change"]) / m.UNIT,
        np.broadcast_to((s * a / 6 - kl)[:, None], (2, 7)),
        atol=6e-10,
        rtol=0,
    )


def test_horizon_and_exact_projection():
    bank = m.marker.integer_bank()
    scale = 2**120
    D = bank.reshape(24, 5, -1).sum(1)
    c = np.asarray(m.marker.COMMON, dtype=object)
    mean = c @ D[:21]
    assert sum(c) > 0 and np.array_equal(mean, c @ D[1:22])
    num = np.asarray([1036, 1580, 1732, 1969, 1094, 1094], dtype=object)
    assert sum(num) == 5 * 1701
    assert np.array_equal(
        1701 * mean[:36].reshape(6, 6).diagonal(), sum(c) * scale * num
    )
    M = bank[:7, :36].reshape(7, 6, 6).diagonal(axis1=1, axis2=2)
    assert all(M[:5, 0] == M[:5, 1]) and num[0] != num[1]
    assert np.array_equal(m.TICKETS @ M, scale * num)
    assert sum(m.TICKETS) == 8505
    # The unique weight relation permits at most one ticket to vanish.
    assert Matrix(M.tolist()).rank() == 6
    assert all(np.array([-1, -1, 0, 2, 0, 0, 0], dtype=object) @ M == 0)
    # Diagonal identity fails on coherent combinations of positions.
    assert np.any(sum(c) * (m.TICKETS @ bank[:7]) != 1701 * mean)
    data = json.loads(m.OUT.read_bytes())
    _, p, a = m.reference()
    odds = 3 - 4 * np.asarray(data["repeat"]) / m.UNIT
    prediction = p + a * np.array(M.T / scale, dtype=float)
    np.testing.assert_allclose(odds, np.stack([prediction] * 2), atol=2.1e-10, rtol=0)
    for row in np.asarray(data["delta_per_sweep"]) / m.UNIT:
        np.testing.assert_allclose(
            row, a * num.astype(float) / 1701, atol=6e-11, rtol=0
        )
