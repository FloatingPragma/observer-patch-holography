"""Held disjoint B contacts with a calibration obtained on the two other cuts."""

from flint import arb, arb_mat, ctx
import numpy as np

from . import interval_ruler as r
from ..row_26.one_visit import bases
from ..row_26 import past_price as past


def gram(steps):
    # Fixed box covers the calibrated pair, with no held samples in the solve.
    k = arb("13.72075277", "0.00002")
    z = arb("-0.013861693", "0.0000002")
    p = r.matrix(steps)
    g = arb_mat(6, 6)
    for i in range(6):
        g[i, i] = 1
        for j in range(i):
            x = (k * (p[i, j] + z)).sqrt()
            assert 0 < x < arb.pi()
            g[i, j] = g[j, i] = x.cos()
    return g


def negative(g, witnesses):
    # Independent ±.0001 in each match changes p by at most .0002.
    # The cosine entry changes by at most (K/2)*.0002 < .00138.
    w = arb_mat(witnesses)
    b = w * g * w.transpose()
    u, v = [sum(abs(x) for x in a) for a in witnesses]
    err = arb(".00138")
    a = b[0, 0] + u * u * err
    d = b[1, 1] + v * v * err
    c = abs(b[0, 1]) + u * v * err
    assert a < 0 and d < 0 and a * d > c * c
    return b


def test_held_inertia():
    with ctx.workprec(192):
        k, z = r.fit()
        assert abs(k - arb("13.72075277")) < arb("0.00002")
        assert abs(z - arb("-0.013861693")) < arb("0.0000002")
        for cuts in ((2,), (0, 4)):
            g = gram(cuts)
            negative(g, [[3, -2, 1, 1, -2, 3], [2, -3, 2, -2, 3, -2]])
        for cuts in ((0,), (4,), (0, 2), (2, 4)):
            g = gram(cuts)
            assert g.det() < 0
            assert sum(a * a for a in g.inv().entries()) < 34**2
            assert 5 * arb(".00138") * 34 < 1


def test_opposing_sources():
    # Use the perturbation at its actual B stop 2. The mixed-stop matches
    # vary, while the equal-time matches on either side do not.
    w = past.witness()
    for edges in ((), (0,), (2,), (4,), (0, 2), (0, 4), (2, 4), (0, 2, 4)):
        x = w
        for e in edges:
            x = past.exchange(x, e)
        left = int(2 in edges and 0 not in edges)
        right = int(2 in edges and 4 not in edges)
        signs = {
            (0, 2): -left,
            (0, 3): left,
            (1, 2): left,
            (1, 3): -left,
            (2, 4): right,
            (2, 5): -right,
            (3, 4): -right,
            (3, 5): right,
        }
        for pair, swap in past.PAIRS.items():
            assert past.odd(x, swap) == 486 * signs.get(pair, 0)
    assert 486 / (2 * past.NORM * past.SIZE * 400) + 0.000074 < 0.0001


def test_mixed_time_reading():
    # Relabel the two disjoint contacts so holders 1,2 give the early and
    # late answers, respectively. Both contacts actually occur.
    eye = np.eye(81)
    words = np.arange(81).reshape((3,) * 4)

    def swap(i):
        return eye[words.swapaxes(i, i + 1).ravel()]

    late = (eye + 1j * swap(2)) / (1 + 1j)
    both = (eye + 1j * swap(0)) / (1 + 1j) @ late
    effect = np.zeros_like(both)
    for basis in bases():
        for ray in basis.T:
            measure = np.outer(ray, ray.conj())
            early = np.kron(np.kron(np.eye(3), measure), np.eye(9))
            final = np.kron(np.eye(9), np.kron(measure, np.eye(3)))
            branch = final @ both @ early
            effect += branch.conj().T @ branch / 4
    predicted = late.conj().T @ (eye + swap(1)) @ late / 4
    np.testing.assert_allclose(effect, predicted, atol=2e-15, rtol=0)


def test_endpoint_clock():
    with ctx.workprec(192):
        for cuts, ref, mirror in (
            ((0,), (), False),
            ((4,), (), True),
            ((2, 4), (0, 2, 4), False),
            ((0, 2), (0, 2, 4), True),
        ):
            # Across the isolated outer turn keep the other four events fixed.
            # The order here is endpoint on ref, endpoint on cuts, four anchors.
            old, new = gram(ref), gram(cuts)
            site = 5 if mirror else 0
            ids = [3, 2, 1, 0] if mirror else [2, 3, 4, 5]
            g = arb_mat(6, 6)
            for i in range(2):
                for j in range(2):
                    g[i, j] = 1  # smallest causal inner product
            for i, x in enumerate(ids, 2):
                for j, h in enumerate((old, new)):
                    g[i, j] = g[j, i] = h[site, x]
                for j, y in enumerate(ids, 2):
                    g[i, j] = old[x, y]
                    assert abs(old[x, y] - new[x, y]) < arb(".0001")
            b = negative(g, [[0, 0, -5, 1, 8, -10], [-9, 4, 0, -2, 2, -6]])
            assert b[0, 0] < arb("-1.82") and abs(b[0, 1]) < arb(".02")
            assert b[1, 1] < arb("-1.72")
            # At gamma=0.977 already two negative directions are forced
            # on the ideal rates. Gamma increasing only decreases b[1,1].
            assert b[1, 1] + 72 * arb(".023") < -arb(".001")
            assert -b[0, 0] * arb(".001") > b[0, 1] ** 2
