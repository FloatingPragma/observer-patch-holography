"""Independent local motion, angular and measurement checks for the stationary screen."""

import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.standing import (
    compare as c,
    modes as m,
)


def test_match_and_free_advance():
    # Check the shift of each Gaussian column, not just variances.
    xy = np.array([[0, 0], [71, -32], [96, 0], [256, 0]])
    stencil = xy[:, None, :] + c.OFFSETS
    b, z = m.features(stencil, t=15)
    b1, z1 = m.features(xy, t=16)
    arr = z.reshape(len(xy), 7, -1)
    np.testing.assert_allclose(
        b[::7] - m.H * (6 * arr[:, 0] - arr[:, 1:].sum(axis=1)), b1, atol=3e-14
    )
    np.testing.assert_allclose(z[::7] + m.H * b1, z1, atol=3e-14)
    x = np.vstack(m.features(xy, t=c.HORIZON))
    y = np.vstack(m.features(xy, t=0))
    np.testing.assert_allclose(x @ x.T, y @ y.T, atol=4e-14)
    ref = m.features(c.OFFSETS, t=91)
    for harmonic in (-1, 1, 2):
        actual = m.features(c.OFFSETS, t=91, harmonic=harmonic)
        np.testing.assert_allclose(actual, ref, atol=3e-15)


def torus_gram(harmonic, period=32, radius=12):
    # Complete smaller torus. Compare full work matrices on every input.
    i, j = np.meshgrid(
        np.arange(-period // 2, period // 2),
        np.arange(-period // 2, period // 2),
        indexing="ij",
    )
    inside = np.maximum.reduce([abs(i), abs(j), abs(i + j)]) <= radius
    xy = np.column_stack((i[inside], j[inside]))
    b, z = m.features(xy, np_=12, na=96, harmonic=harmonic)
    B = np.zeros((period, period, b.shape[1]))
    Z = np.zeros_like(B)
    B[inside], Z[inside] = b, z
    B[~inside] = -b.sum(axis=0) / (~inside).sum()
    np.testing.assert_allclose(B.sum(axis=(0, 1)), 0, atol=5e-12)
    Z[~inside] = m.H * B[~inside] / 2
    q = Z - m.H * B / 2

    def gram(x):
        u = x.reshape(-1, b.shape[1])
        return u.T @ u

    def grad(x):
        return sum(gram(x - np.roll(x, tuple(u), axis=(0, 1))) for u in m.U[:3])

    return m.H / (2 * m.KAPPA) * (gram(B) + grad(q) - grad(B) / 36)


def test_whole_chart_cost_matches_for_every_draw():
    gram = torus_gram(1)
    for k in (-1, 2):
        np.testing.assert_allclose(gram, torus_gram(k), atol=4e-15)
    assert np.trace(gram) > np.trace(torus_gram(0))
    np.testing.assert_allclose(
        c.work.total(32, 12, 12, 96),
        [np.trace(torus_gram(0)), np.trace(gram)],
        rtol=1e-13,
    )


def test_convergence_and_aperture():
    xy = np.column_stack((m.U[:, 0], m.U[:, 1])) + np.array([160, 0])
    for k in (-1, 0, 1):
        b = m.features(xy, harmonic=k)[0]
        y = m.features(xy, np_=240, na=960, harmonic=k)[0]
        np.testing.assert_allclose(b @ b.T, y @ y.T, atol=5e-15)
    # Sloped plane-wave pulse. All seven trace delays come from local offsets.
    t = np.arange(173)[:, None, None]
    ref = c.OFFSETS @ m.BASIS

    def beam(theta):
        u = ref @ np.array([np.sin(theta), np.cos(theta)])
        return np.exp(-(((t - 84 - u / c.f.C) / 20) ** 2))

    for angle in [-0.01, 0.01]:
        np.testing.assert_allclose(
            c.bearing(beam(0), beam(angle) - beam(0)), angle, atol=1e-6
        )


def test_receipt_and_control():
    record = c.run()
    c.f.verify(record, json.loads((c.HERE / "readings.json").read_text()))
    data = record["experiments"]
    for r, y in data["0"]["runs"].items():
        np.testing.assert_allclose(y["angle_ratio"], 1, atol=0.003)
        np.testing.assert_allclose(y["delay_ratio"], 1, atol=0.021)
        np.testing.assert_allclose(
            y["delay"], data["2"]["runs"][r]["delay"], rtol=1e-12
        )
        assert data["-1"]["runs"][r]["delay"][0] < 0.04 * y["delay"][0]
        assert data["1"]["runs"][r]["delay"][0] > 3.9 * y["delay"][0]
    # Zero source or zero encounter leaves no difference relative to blank.
    r = 96
    g = c.kernel(r)
    x = np.column_stack((c.f.ROW, 0 * c.f.ROW))
    var = (m.features(x)[0] ** 2).sum(axis=1)
    for v, w in ((var * 0, 2), (var, 0)):
        out = c.effects(g, r, v, turns=w) if w else c.effects(g * 0, r, v)
        assert not np.any(out["delay"] + out["bearing"])
