"""All colour columns, degenerate coherences, local stress and shell control."""

import json

import numpy as np

from . import stationary_pair as m
from .history_check import compare


def test_no_opposite_phase():
    _, (a, b) = m.t.reg.f.st.src.inputs()
    j = m.twice_step(np.eye(243), 1j) / 2
    assert np.array_equal(j, a[m.R])
    assert np.array_equal(j @ j, b @ a)
    assert m.certificate(1009, 469)["gcd_degree"] == 0


def test_degenerate_and_control():
    _, x, y = m.t.c.score_clock.launches()
    pair = np.stack([x, y], axis=1)
    assert np.array_equal(pair.T @ pair, 10 * np.eye(2))
    for h in (0, 1):
        left, right = m.SWAP[h::2]
        # The whole plane sees the same phase in each layer.
        assert np.array_equal(pair[left], -pair[right])
    out = np.array([[12, 4], [4, 8]])
    for k in range(4):
        expected = out if k in (0, 3) else 20 * np.eye(2) - out
        assert np.array_equal(pair.T @ (pair - pair[m.SWAP[k]]), expected)
    # The first two repeats cannot by themselves certify stationarity.
    states, _ = m.t.sb.trials()
    slots = m.t.reg.channels(states["minus"])[:, -3:].sum(axis=1)
    pred = m.predict(slots[0], slots[3])[0]
    assert abs(pred - slots).max() > 0.1


def test_all_slot_moments_and_receipt():
    read = m.read()
    compare(read, json.loads(m.OUT.read_bytes()), tuple(read["trials"]["coherent"]))
    trial = read["trials"]
    unit = m.t.c.UNIT
    assert trial["coherent"]["two_repeats"] == m.t.pack([2 / 3, 7 / 12])
    assert trial["coherent"]["shell_means"] == [16 * unit] * 2
    assert trial["erased"]["shell_means"] == [18 * unit, 26 * unit]
    for do, di in [(1, 0), (0, 1)]:
        odd, e, s = m.predict(do, di)
        assert np.array_equal(s.mean(axis=0), np.full(5, do))
        weights = np.arange(1, 4)[:, None] * m.t.reg.TICKETS
        rest = weights @ e
        assert np.array_equal(
            rest, np.array([6, 96, 366]) * do + np.array([12, 84, 204]) * di
        )
        for pressure in s:
            assert np.array_equal(weights @ pressure, np.array([6, 60, 210]) * do)
        assert np.array_equal(
            2 * np.diff(rest) / [3, 5], [60 * do + 48 * di, 108 * do + 48 * di]
        )
        for v in m.t.sb.SPEED:
            pred = m.t.reg.TICKETS @ ((e + v**2 * s[0]) / (1 - v**2))
            np.testing.assert_allclose(
                m.t.sb.tickets(v) @ odd, pred, atol=1e-12, rtol=0
            )
