"""Unfiltered stop labels, discrete translations and the continuous support bound."""

import json
import numpy as np
from scipy.spatial import cKDTree
import sympy as sp
from . import moving_source as m


def test_measured_path_and_score():
    saved = json.loads(m.OUT.read_bytes())
    out = m.report()
    a, b = (np.array(t.pop("ordered_labels")) for t in (out, saved))
    assert out == saved and np.max(abs(a - b)) <= 1
    p = m.changes()
    unit = np.array(
        [-1 / 6, (1 - sp.sqrt(3)) / 12, (1 + sp.sqrt(3)) / 12, 0], dtype=float
    )
    expected = np.zeros((4, 2, 27))
    for t, c in ((1, 0), (2, 1)):
        expected[t, c, [1, 10, 18]] = unit[:3]
    np.testing.assert_allclose(p[:4], expected, atol=2e-14, rtol=0)
    # The only nonzero triple difference on each of four stops couples the
    # two outer marker positions. Check also triples not carrying either ball.
    for j, d in enumerate(m.delta()):
        if j >= 4:
            break
        for k in range(4):
            x = m.local(d, [k, k + 1, k + 2])
            target = np.zeros_like(x)
            if k == j:
                target[9, 1] = (-1 + 1j) / 4
                target[1, 9] = (-1 - 1j) / 4
            np.testing.assert_allclose(x, target, atol=1e-14, rtol=0)
    # A later control loses positivity despite the same total.
    np.testing.assert_allclose(
        p[5] @ np.repeat(m.e.VALUES, m.e.RANKS), [0, -0.25], atol=1e-14
    )
    # Independent polynomial spectral calculation on a one-marker triple.
    t = sp.eye(3)
    left = (t - t[:, [1, 0, 2]]) / 2
    right = (t - t[:, [0, 2, 1]]) / 2
    turn = t - (1 + sp.I) * left
    q = sp.expand(left + 2 * turn.H * right * turn)
    z = sp.zeros(3)
    z[0, 2] = (-1 + sp.I) / 4
    z[2, 0] = sp.conjugate(z[0, 2])
    values = (0, (3 - sp.sqrt(3)) / 2, (3 + sp.sqrt(3)) / 2)
    assert sp.expand(sp.trace(q * z)) == sp.Rational(1, 2)
    assert sp.expand(sp.trace(q.conjugate() * z)) == 0
    projectors = []
    for value in values:
        proj = sp.eye(3)
        for other in values:
            if other != value:
                proj = proj * (q - other * t) / (value - other)
        projectors.append(sp.simplify(sp.trace(proj * z)))
    assert projectors == [
        -sp.Rational(1, 6),
        (1 - sp.sqrt(3)) / 12,
        (1 + sp.sqrt(3)) / 12,
    ]


def test_surviving_offsets():
    names, ids, grid, _ = m.survey()
    assert len(names) == 5113
    _, (a, b) = m.slab.pilot()
    p = grid @ np.array([[a, 0, 0], [0, 0, b], [0, b, 0], [0, a, 0]]) / (2 * m.slab.S)
    assert np.max(abs(m.rounded() / m.SCALE - p)) < 1.01 / m.SCALE
    tree = cKDTree(p)
    offset = p - p[ids[2]]
    distances = np.array([tree.query(offset + p[j], p=np.inf)[0] for j in ids[1:5]])
    assert np.sort(distances.max(axis=0))[1] > 0.03101
    assert names[np.argmin(distances.max(axis=0))] == 290
    assert m.offsets() == [287, 34, 1]
    # Noncentre probability allowed by a speed excess d at all three visits.
    d = 1e-7
    bound = 6 * ((1 + d) ** 2 - 1) / 0.031**2
    assert bound < 0.00125
    assert (1 - bound) * np.pi**2 / 8 > 1.220592


def test_profile_inequality():
    # Negative transverse projection. Rational vertices of the large-t
    # polygon in (u/t, -h/t), including a slightly relaxed second side.
    r = sp.Rational

    def f(x, y):
        return x * x + y * y + y / 3

    assert (r(1, 4) + r(81, 100) ** 2) / 2 + r(81, 300) < r(3, 4)
    a, b = sp.sqrt((1 + 1 / sp.sqrt(5)) / 2), sp.sqrt((1 - 1 / sp.sqrt(5)) / 2)
    s, c = 2 * a * b, a * a - b * b
    assert (1 + c) / (2 * s) < r(81, 100)
    assert 1 / (2 * s) < r(56, 100) and sp.simplify(c / s) == r(1, 2)
    assert (1 + 2 * (4 * b * b - 1)) / (4 * a * b) < r(68, 100)
    assert b / a > r(1, 2)
    for x, y in [
        (-r(1, 2), 0),
        (-r(1, 2), r(43, 100)),
        (-r(3, 25), r(62, 100)),
        (r(1, 2), r(31, 100)),
        (r(1, 2), 0),
    ]:
        assert f(x, y) < r(3, 4)
    bound = 4 * r(489, 1000) * r(2122, 10000)
    assert bound < r(416, 1000)
    assert (r(3, 5) - bound) / 41 > r(45, 10000)
    # Limiting full Gibbs upper certificate still requires a larger radius.
    assert 1 - 8 * 0.57861815 / np.pi**2 > float(bound)
