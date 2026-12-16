"""Native electric-sector comparison and compact two-packet identities."""

import json

import numpy as np
import pytest

from ...dynamics import Sector
from . import native_scattering as s


def test_rounded_field_sector_matches_every_frame_phase():
    n = 10
    edges = [(i, i + 1) for parity in (0, 1) for i in range(parity, n - 1, 2)]
    labels = dict.fromkeys(range(n), 1) | {0: 5, 1: 2}
    sec = Sector(edges, labels, [-2] * (n - 1))
    row, col = np.array([(w.index(5), w.index(2)) for w in sec.words]).T
    expected = np.where(np.array(edges)[:, 0] < row[:, None], 2, -2)
    np.testing.assert_array_equal(sec.fluxes, expected)
    assert sec.exterior == (-1,) + (1,) * (n - 2) + (-1,)
    psi = np.cos(row - col) + 1j * np.sin(2 * row + col)
    psi /= np.linalg.norm(psi)
    state = np.zeros((n, n), complex)
    state[row, col] = psi
    for t in (1, 2, 5):
        direct = sec.evolve(t, psi) * np.exp(1j * t * 4 * (n - 1) / 108)
        np.testing.assert_allclose(
            s.flight(state, t)[row, col], direct, rtol=0, atol=1e-12
        )


def test_compact_identity_both_orders_every_visit():
    # Non-wave controls on a different window.
    f, g = np.zeros((2, 44), complex)
    f[13:17] = [2, 1j, -1 - 2j, -1 + 1j]
    g[22:25] = [1j, 2, -2 - 1j]
    waves = np.stack([f, s.primitive(f), g, s.primitive(g)], axis=1)
    start = np.outer(waves[:, 1] + 1j * f, g) - np.outer(f, waves[:, 3])
    np.testing.assert_array_equal(np.tril(start), 0)
    for t in range(13):
        a, u, b, v = s.singles(waves, t).T
        d = np.outer(u, b) - np.outer(a, v)
        w = np.outer(a, b) - np.outer(b, a)
        predicted = np.tril(d, -1) + np.triu(d + 1j * w, 1)
        np.testing.assert_array_equal(s.flight(start, t), predicted)


def test_gain_and_actual_held_product_positions():
    saved = json.loads(s.OUT.read_text())
    for i, row in enumerate(saved["rows"]):
        x = row["x"]
        geom, ordinary, pair, changed = s.experiment(x)
        np.testing.assert_allclose(ordinary, row["single_pairs"], rtol=0, atol=1e-11)
        np.testing.assert_allclose(pair, row["released"], rtol=0, atol=1e-11)
        residual = s.slope(geom, ordinary, pair)
        np.testing.assert_allclose(residual, row["residual"], rtol=0, atol=1e-11)
        if i == 0:
            gamma, square = s.calibrate(residual)
            assert gamma == pytest.approx(1, abs=1e-11)
            assert square == pytest.approx(gamma**2, abs=1e-11)
            assert abs(np.linalg.det(residual[:, 1:])) > 0.033
            assert np.linalg.norm(np.linalg.inv(residual[:, 1:]), np.inf) < 24
            assert abs(residual @ [1, -1, 1]).max() > 0.08
        target = pair[:, 0, 0].copy()
        pair[:, 0, 0] = np.nan
        predicted, gain = s.predict(geom, ordinary, pair, gamma)
        assert gain < 1
        c = s.coefficients(geom, 1)
        assert np.sum(abs(s.coefficients(geom, 0))) / abs(c[0, 0]) < 1.9
        for other in (target, row["prediction"], row["counts"]):
            np.testing.assert_allclose(predicted, other, atol=1e-11, rtol=0)
        fake, _ = s.predict(geom, ordinary, changed, gamma)
        assert abs(fake - changed[:, 0, 0]).max() > 0.079
        np.testing.assert_allclose(
            fake, row["extra_sign_prediction"], rtol=0, atol=1e-11
        )
        np.testing.assert_allclose(
            changed[:, 0, 0], row["extra_sign_counts"], rtol=0, atol=1e-11
        )
        assert row["apparent_from_single_pitch"] == pytest.approx(
            2 * x * np.sqrt(1 / target.sum() - 1), abs=1e-10
        )


def test_staggered_twins_all_solo_clocks_and_one_joint_bit():
    same = s.pilots(1)[:, [0, 2]]
    twin = s.pilots(0.5)[:, [0, 2]]
    parity = (-1) ** np.arange(s.SIZE)[:, None]
    np.testing.assert_allclose(twin, parity * same.conj(), atol=1e-13, rtol=0)
    a, b = same, twin
    for t in range(s.STEPS):
        k, _ = s.order(s.SIZE, t)
        a, b = (s.A * y + s.B * y[k] for y in (a, b))
        np.testing.assert_allclose(abs(a) ** 2, abs(b) ** 2, atol=1e-13, rtol=0)
    record = []
    for p in (same, twin):
        out = s.flight(np.outer(*p.T), s.STEPS)
        record.append(np.sum(np.tril(abs(out) ** 2, -1)))
    np.testing.assert_allclose(
        record, [0.7895302492620337, 0.5026504526639216], atol=1e-12, rtol=0
    )
