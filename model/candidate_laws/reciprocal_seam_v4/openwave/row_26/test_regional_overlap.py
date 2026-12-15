"""Sharp calibration controls on the actual folded guide and on straight rulers."""

from flint import arb, ctx
from itertools import permutations, product
import numpy as np
import sympy as sp


def test_folded_ball():
    with ctx.workprec(128):
        a, b = (((1 + sign / arb(5).sqrt()) / 2).sqrt() for sign in (1, -1))
        # x,y in the two measured pilot axes. Origin at 288.
        positions = [(0, 0), (a, -b), (2 * a, -2 * b), (3 * a, -b), (2 * a, 0), (a, 0)]

        def squared(i, j, x=0, y=0, z=0):
            u, v = positions[i]
            s, t = positions[j]
            dx, dy = s - u + x, t - v + y
            return dx * dx + dy * dy + z * z

        def kernel(i, j, x=0, y=0, z=0):
            q = 1 - squared(i, j, x, y, z)
            assert not q.contains(0)
            return max(arb(0), q)

        def readings(w):
            inner = w[2] + w[3]
            near = w[1] + w[4]
            return [inner, inner + near, inner + 2 * (near + w[0] + w[5])]

        # Convolution with uniform surface measure at radius 1.
        def shell(i, j):
            if i == j or (i, j) == (2, 0):
                assert abs(squared(i, j) - (0 if i == j else 4)) < arb("1e-27")
                return arb(0)
            d = squared(i, j).sqrt()
            return d * (2 - d) ** 2 / 8 if d < 2 else arb(0)

        for centre in (2, 3):
            w = [shell(centre, j) for j in range(6)]
            scores = readings(w)
            if centre == 2:
                assert arb(".75327688") < scores[-1] < arb(".75327689")
            else:
                assert max(scores) < arb(".435")
            assert min(scores) > arb(".12")
            assert max(abs(x - arb(".4")) for x in scores) < arb(".35327689")
            # Two examples not restricted to isotropic profiles.
            h = (arb(3) / 5).sqrt()
            for x, y, z in ((0, 0, h), (0, 0, -h), (-b * h, a * h, 0)):
                w = [kernel(centre, j, x, y, z) for j in range(6)]
                assert max(abs(x - arb(".4")) for x in readings(w)) < arb("1e-25")
        assert 1 - 5 * arb(1) / 32 > arb(".754")
        assert arb(7) / 16 + arb(3) / 8 > arb(".754")
        assert -arb(3) / 2 + 4 / (3 * arb(3).sqrt() * arb(".75")) < 0


def test_spherical_average():
    r, d, x = sp.symbols("r d x", positive=True)
    start = (d**2 + r**2 - 1) / (2 * d * r)
    w = sp.integrate((1 - d**2 - r**2 + 2 * d * r * x) / 2, (x, start, 1))
    assert sp.simplify(w - (1 - (d - r) ** 2) ** 2 / (8 * d * r)) == 0
    w1 = sp.factor(w.subs(d, 1))
    assert sp.expand(w1 - r**2 / 8 - r * (1 - r) * (4 - r) / 8) == 0
    assert sp.diff(w1, r).subs(r, sp.Rational(2, 3)) == 0
    assert (
        sp.expand(
            sp.diff(w, r)
            - (4 * r * (d - r) * (1 - (d - r) ** 2) - (1 - (d - r) ** 2) ** 2)
            / (8 * d * r**2)
        )
        == 0
    )


def test_sharp_three_axes():
    c = np.sqrt(2) - 1
    e = 0.6 * c / (6 - 2 * c)
    assert 0.04805658 < e < 0.04805659
    weight = 0.6 + 2 * e
    x = np.array(
        [
            np.array(w) * sign
            for w in permutations((1 / np.sqrt(2), 0.5, 0.5))
            for sign in product((-1, 1), repeat=3)
        ]
    )
    for direction in np.eye(3):
        neighbours = []
        for sign in (-1, 1):
            neighbours.append(
                weight * np.maximum(0, 1 - ((x + sign * direction) ** 2).sum(1)).mean()
            )
        np.testing.assert_allclose(neighbours, [e, e], rtol=0, atol=1e-15)
        np.testing.assert_allclose(
            1 - weight + e * np.arange(1, 4),
            [0.4 - e, 0.4, 0.4 + e],
            rtol=0,
            atol=1e-15,
        )


def test_nonorthogonal():
    # Extremes of a cube plus an octahedron after mapping through M^-1.
    def largest(dot, c):
        gram = np.eye(3)
        gram[0, 1] = gram[1, 0] = dot
        corner = np.array(list(product((-1, 1), repeat=3)))
        v = corner[:, None, :] + c * np.vstack([np.eye(3), -np.eye(3)])
        return ((v @ np.linalg.inv(gram)) * v).sum(2).max()

    assert abs(largest(0.3, 0) - 27 / 7) < 1e-14
    assert largest(0.3, 0.04907) < 4 < largest(0.3, 0.04908)
