"""Independent work histories and arm readout on the full twelve-site envelope."""

from itertools import combinations
import json

import numpy as np
import pytest

from . import gap_echo as m


@pytest.mark.parametrize("side", "NP")
def test_all_attempts(side):
    # All nine stocks on 444..455 without conditioning on a separation.
    x = np.array(list(combinations(range(20, 32), 9)))
    order = np.array(list(combinations(range(9), 3)))
    stocks = np.ones((len(order), 3, 9), dtype=int)
    for i, weak in enumerate(order):
        for j, w in enumerate(weak):
            stocks[i, :, w] = 5 if side == "N" else 4
            stocks[i, j, w] = 4 if side == "N" else 5
    body = stocks.reshape(-1, 9)
    words = np.zeros((len(x), len(body), 32), dtype=int)
    words[
        np.arange(len(x))[:, None, None],
        np.arange(len(body))[None, :, None],
        x[:, None, :],
    ] = body
    w = words.reshape(-1, 32)
    wide, left = m.q.permutation(10, -9)
    _, right = m.q.permutation(10, 9)
    base = m.q.squares(w[:, wide], side)
    assert np.abs(base - m.q.squares(w, side)).max() <= 1116
    a, b = (m.q.squares(w[:, p], side) - base for p in (left, right))
    assert np.array_equal(a, -b)
    assert np.all(b % 9 == 0) and abs(b).max() <= 243
    for p in (left, right):
        assert np.array_equal(w[:, p][:, np.argsort(p)], w)
    for g in np.unique(b // 9):
        values = [m.echo(g, i / 720).imag for i in (1, 2, 3)]
        assert abs(np.dot([45, -9, 1], values) / 30 - g / 40) <= (27 / 40) ** 7 / 140
        assert m.echo(g, np.pi / 216, matched=True) == 1
        assert m.echo(g, np.pi / 216, copy=True) == int(g == 0)
        # Apply the phase on the actual rungs then reverse the shifts.
        amps = np.zeros((2, 487), complex)
        for i, change in enumerate((-9 * g, 9 * g)):
            amps[i, 243 - change] = 1 / np.sqrt(2)
            amps[i] *= np.exp(-1j * np.pi / 216 * np.arange(487))
            amps[i] = np.roll(amps[i], change)
        assert np.flatnonzero(np.linalg.norm(amps, axis=0)).tolist() == [243]
        np.testing.assert_allclose(
            2 * np.vdot(*amps), m.echo(g, np.pi / 216), atol=2e-15, rtol=0
        )


def test_arms():
    rec = json.loads(m.OUT.read_bytes())
    assert rec == m.report()
    assert rec["N"]["all_attempts_contrast"][1] < -0.02366
    assert rec["P"]["all_attempts_contrast"][0] > 0.00221
    for side, angles in (("N", [0.25, 0, -0.25]), ("P", [1, -0.25, 0])):
        for r, k in zip(rec[side]["by_minority"], angles, strict=True):
            np.testing.assert_allclose(
                r["x"] + 1j * r["y"], np.exp(1j * np.pi * k), atol=1e-12, rtol=0
            )
