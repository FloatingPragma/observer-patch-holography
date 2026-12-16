"""Coherent colour transport, interventions, and the pooled binary trial."""

import json
from math import pi, sqrt
import numpy as np
from scipy.linalg import expm

from . import colour_range as cr


def test_interleaved_transport():
    sheet = cr.cp.guide.registration()["1235"]
    s, cal, x, loc = cr.cp.guide.open_guide(sheet, [3], [1])
    ports, g = cr.frames(sheet)
    assert ports == [1, 8, 1, 0, 1, 3]
    visitor = np.argmax(loc == 1, axis=1)
    ops = [expm(-1j * s._generator(layer)) for layer in s.layers]
    # All 140 positions/words, all 20 launch columns, all three colours.
    axis, angle = 1, 2
    mats = g[:, axis, angle]
    offset = mats @ cr.adj(mats[6])
    y = x[:, :, None, None] * np.eye(3)
    for i in range(7):
        touches = []
        for a, b in cal[i % 3]:
            edge = a - 1, (b - 1) % 7
            w = cr.word(ports[cr.EDGES.index(edge)])[axis, angle]
            mask = visitor == edge[1]
            touches.append((w, mask))
            y[mask] = w.T @ y[mask]
        op = ops[i % 3]
        y = (op @ y.reshape(140, -1)).reshape(y.shape)
        x = op @ x
        for w, mask in touches:
            y[mask] = w @ y[mask]
        np.testing.assert_allclose(
            y, x[:, :, None, None] * offset[visitor, None], atol=2e-14, rtol=0
        )
    # Invert the last outgoing pulse on 45 alone.
    w, mask = touches[0]
    assert (visitor[mask] == 4).all()
    assert np.linalg.norm(w.T @ w.T @ y[mask] - y[mask]) > 0.05


def test_stop_intervention():
    sheet = cr.cp.guide.registration()["1235"]
    six, seven, asked = cr.stops(sheet)
    g = pi / 4
    w = np.hypot(g, 1 / 216)
    p = (g * np.sin(w) / w) ** 2
    np.testing.assert_allclose(
        asked[4], p * six[3] + (1 - p) * six[4], rtol=0, atol=3e-15
    )
    assert np.linalg.norm(asked[4] - seven[4]) >= 0.00061020 * np.sqrt(20)

    def change(a):
        return np.einsum("kij,ji->k", a, cr.cp.directions()[-1] / 20).real

    np.testing.assert_allclose(change(asked), 0, atol=1e-15)
    u = change(seven)
    assert 0.00061020 < u[3] < 0.00061021
    np.testing.assert_allclose(u, u[3] * np.array([0, 0, 0, 1, -1, 0, 0]), atol=1e-15)


def test_geometry_and_sampling():
    # Angular differentiation, including the Nyquist cosine.
    t = np.arange(12) * pi / 6
    for k in range(7):
        assert abs(np.exp(1j * k * t) @ cr.angles() + k**2) < 1e-13
    check = cr.report()
    for k, v in json.loads(cr.OUT.read_text()).items():
        val = check[k]
        if k == "simulation":
            assert val["plus"] == v["plus"]
            for name in ("interval", "contrasts", "radius_per_mean"):
                np.testing.assert_allclose(val[name], v[name], atol=1e-12, rtol=0)
        elif k in (
            "squares",
            "mixed_changes",
            "complement_rates",
            "signed_means",
            "recovered_square",
        ):
            np.testing.assert_allclose(v, val, atol=1e-10, rtol=0)
        else:
            assert v == val
    s = 2 + 2 / sqrt(5)
    assert abs(check["recovered_square"] - s) < 1e-10
    np.testing.assert_allclose(
        check["squares"],
        [[s, 1, 0, 1, s, 1 + 2 * s, 1], [1 + 2 * s, s, 1, 0, 1, s, s]],
        atol=2e-13,
        rtol=0,
    )
    sim = check["simulation"]
    lo, hi = sim["interval"]
    assert lo < s < hi < 3
    np.testing.assert_allclose(
        sim["contrasts"],
        check["mixed_changes"][-1][1:],
        atol=2 * sim["radius_per_mean"],
        rtol=0,
    )
