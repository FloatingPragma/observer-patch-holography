"""Independent paths, sharp duration and phase sensitivity for the pair action."""

import json

import numpy as np
from scipy.linalg import expm

from . import charged_action as c


def test_replay_and_fringe():
    data = json.loads(c.OUT.read_bytes())
    fresh = c.read()
    for key in ("manifest_sha256", "pilot_sha256"):
        assert data[key] == fresh[key]
    assert tuple(data["holders"]) == fresh["holders"]
    np.testing.assert_allclose(data["pitches"], fresh["pitches"], atol=1e-13, rtol=0)
    for case in c.CASES:
        for i, row in enumerate(data["records"][case]):
            for name in row:
                np.testing.assert_allclose(
                    row[name], fresh["records"][case][i][name], atol=1e-13, rtol=0
                )
            a, b, minus, plus_i = data["pitches"][i]
            phase = (1 - minus / a) + 1j * (1 - plus_i / a)
            assert abs(a - b) < 1e-14 and abs(phase - np.exp(1j * c.PITCH[i])) < 1e-14
            factor = 2 * phase.real
            if case != "moved":
                factor += 2
            multiplier = {"extra": 1j, "dephase": 0}.get(case, 1)
            assert abs(c.ratio(row) - factor * c.coefficients() * multiplier) < 1e-12
            assert abs(row["direct"] - 0.00522723207561553) < 1e-14
            assert min(row["terminal"]) >= 0 and max(row["terminal"]) <= 1
    assert abs(c.coefficients() + 0.5j) > 0.09


def test_no_earlier_occupied_B_return_and_no_outside_phase():
    s, pairs, _ = c.p.guide(c.p.c.waves.wiring(False), 0)
    p, j = [
        [pairs.index((x, x + 1)) for x in range(parity, 11, 2)] for parity in range(2)
    ]
    a, b = [expm(-1j * s._generator(layer)) for layer in s.layers]
    # Alter only the occupied B phase. The A contact remains unchanged.
    changed = b.copy()
    changed[j] *= -1j
    z = w = np.eye(len(pairs))[:, p]
    for n in range(1, 7):
        if n % 2:
            z, w = a @ z, a @ w
        else:
            z, w = b @ z, changed @ w
        if n < 6:
            np.testing.assert_allclose(z[p], w[p], atol=1e-14)
    assert abs(z[p[2], 2] - w[p[2], 2]) > 0.09
    # With the intervening occupied B alternatives removed, no change at six.
    residual = a @ b @ a[:, p]
    residual[j] = 0
    assert np.linalg.norm(((b @ a @ b - changed @ a @ changed) @ residual)[p]) < 1e-13


def test_full_unpulsed_probabilities_and_charge_prices():
    s, pairs, _ = c.p.guide(c.p.c.waves.wiring(False), 0)
    for price, (x, y) in zip(s.electric, pairs, strict=True):
        assert abs(price - (11 + x - y) / 12) < 1e-13
    data = json.loads(c.OUT.read_bytes())
    for k, row in zip(c.PITCH, data["records"]["native"], strict=True):
        source = np.zeros(len(pairs), complex)
        for n in [-1, 0, 1]:
            source[pairs.index((4 + 2 * n, 5 + 2 * n))] = np.exp(1j * n * k) / np.sqrt(
                3
            )
        y = s.evolve(6, source)
        assert abs(abs(y[pairs.index((4, 5))]) ** 2 - row["terminal"][0]) < 1e-13


def test_turning_off_the_electric_price_keeps_the_zero():
    s, pairs, _ = c.p.guide(c.p.c.waves.wiring(False), 0)
    s.electric[:] = 0
    for k, row in zip(c.PITCH, c.experiment(s, pairs, "native"), strict=True):
        assert abs(c.ratio(row) + 1j * (1 + np.cos(k))) < 1e-13
