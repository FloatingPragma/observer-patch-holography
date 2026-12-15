"""Sharp two-way tag window for four-visit stationary inputs, unknown gains."""

from itertools import permutations, product

from flint import acb_mat, arb, ctx
import numpy as np
from sympy import Matrix, Poly, Rational as R, diag, symbols

from . import five_history as h, five_signal as s

STOPS = s.STOPS[:6]
D = diag(*[int(i == 0) for i, _ in STOPS])


def equal_pair(stops):
    m = s.centred(stops)
    m[:, 1] += m[:, 2]
    m.col_del(2)
    return m


M = equal_pair(STOPS)
(V,) = M.T.nullspace()
V = V / (-V[1])
REDUCED = [0, 2, 3, 4, 5]
INV = M[REDUCED, :].inv()


def test_stationary_implies_equal_neighbours():
    """No opposite eigenvalues of U on any two colour stocks, even across sectors."""
    stocks = {
        tuple(sorted((w.count(k) for k in range(3)), reverse=True))
        for w in product(range(3), repeat=5)
    }
    x = symbols("x")
    f = Poly(1, x, modulus=13)
    for counts in sorted(stocks):
        stock = tuple(k for k, n in enumerate(counts) for _ in range(n))
        words = sorted(set(permutations(stock)))
        eye = Matrix.eye(len(words))

        def turn(j):
            indices = [
                words.index(w[:j] + w[j : j + 2][::-1] + w[j + 2 :]) for w in words
            ]
            return eye + 5 * eye[indices, :]  # i -> 5 mod 13, omit common denominator

        reverse = eye[[words.index(w[::-1]) for w in words], :]
        a = turn(1) * turn(3)
        b = turn(2) * turn(0)
        u = reverse * a
        assert u**2 == b * a
        assert turn(2) * u == u * turn(1)
        f *= Poly(u.charpoly(x).as_expr(), x, modulus=13)
    assert f.degree() == 66
    assert f.gcd(f.compose(Poly(-x, x, modulus=13))).degree() == 0


def recover(readings):
    """Inputs are measured differences from the two prearrival baselines."""
    shared = {0: (V.T * D * readings)[0], 4: -(V.T * (Matrix.eye(6) - D) * readings)[0]}
    assert min(shared.values()) > 0
    u = INV * Matrix([readings[i] / shared[STOPS[i][0]] for i in REDUCED])
    assert u[0] > 0
    return u / u[0], {k: shared[k] * u[0] for k in shared}


def test_two_gains_and_error():
    assert M.rank() == 5 and V.T * M == Matrix.zeros(1, 5)
    c = V.T * D * M
    assert min(c) > 0 and c[0] > R(15, 100)
    for sender in (0, 4):
        assert sum(abs(V[j]) for j, (i, _) in enumerate(STOPS) if i == sender) < R(
            133, 100
        )
    assert sum(map(abs, INV[0, :])) < 17
    assert sum(map(abs, INV[3, :])) < 63
    eps = R(1, 10**6)
    amp = 4 + R(133, 25) * (R(2, 3) + 4 * eps) / (R(15, 100) - R(133, 25) * eps)
    assert amp < 28
    assert (63 + 3 * 17) * 28 / (1 - 17 * 28 * eps) < 3200


def examples():
    x = Matrix([64, 16, 16, 40, 1]) / 64
    n = M[:5, :]
    w = n.inv() * D[:5, :5] * n * x
    t = R(1, 16384)
    g = 1 + t * w[0]
    return ((x, {0: 1, 4: 1}), ((x + t * w) / g, {0: g / (1 + t), 4: g}))


def observed(stops, target, gains):
    return Matrix(
        [
            gains[i] * y
            for (i, _), y in zip(stops, equal_pair(stops) * target, strict=True)
        ]
    )


def test_seventeen_insufficient():
    (x, a), (z, b) = examples()
    assert x[3] - z[3] > R(517, 100000)
    assert all(R(994, 1000) < g < R(995, 1000) for g in b.values())
    before = [(i, t) for i in (0, 4) for t in range(18)]
    assert observed(before, x, a) == observed(before, z, b)
    r, u = observed(STOPS, x, a), observed(STOPS, z, b)
    assert r[5] - u[5] > R(262, 100000)
    assert recover(r) == (x, a) and recover(u) == (z, b)


def mixture(x):
    """Enclose weights on actual simple modes and the uniform component."""
    with ctx.workprec(384):
        cols = [
            c for stock, points in h.five.MODES for c in h.five.columns(stock, points)
        ]
        cols.append([arb(1) / 3, arb(1) / 3, arb(0), arb(1) / 27, arb(1)])
        a = acb_mat(
            [[norm, p, f, 2 * p + f + d, alt] for p, f, d, alt, norm, *_ in cols]
        ).transpose()
        assert abs(a.det()) > 0
        w = a.solve(acb_mat([[arb(int(k.p)) / int(k.q)] for k in x]))
        assert all(
            w[j, 0].imag.contains(0)
            and w[j, 0].real > arb(".02")
            and w[j, 0].real.rad() < arb("1e-18")
            for j in range(5)
        )
        return [float(w[j, 0].real) for j in range(5)]


def test_periodic_realisations_and_unseen_stops():
    frames = [(np.kron(np.kron(u, u), u), weight) for u, weight in h.e.frames()]
    blocks = [
        sum(w * u @ m @ u.conj().T for u, w in frames)
        for m in map(h.five.triple, h.five.modes())
    ]
    blocks.append(np.eye(27) / 27)
    effects = dict(h.effects())
    assert h.STOPS[:6] == STOPS
    for x, gains in examples():
        triple = np.einsum("k,kij->ij", mixture(x), blocks)
        rates = []
        for i, n in h.STOPS:
            passes = np.einsum("kij,ji->k", effects[i, n], triple).real
            rates.append(float(gains[i]) * (passes.mean() - 1 / 3))
        early = Matrix([R(round(y * h.UNIT), h.UNIT) for y in rates[:6]])
        u, g = recover(early)
        assert abs(u[3] - x[3]) < R(1, 10**9)
        held = observed(h.STOPS[6:], u, g)
        np.testing.assert_allclose(
            np.array(held, float).ravel(), rates[6:], rtol=0, atol=1e-10
        )
