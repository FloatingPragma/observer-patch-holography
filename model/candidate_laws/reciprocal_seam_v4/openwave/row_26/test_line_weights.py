"""Six real wave coordinates, three probes and four distinct cosine lines."""

from math import acos, e, exp, isclose

import sympy as sp

LINES = (-1, -sp.S.Half, sp.S.Half, 1)
RANKS = (1, 2, 2, 1)
T = sp.diag(*(x for x, rank in zip(LINES, RANKS) for _ in range(rank)))
U, V, W = [sp.Matrix([v]) for v in [(1, 1, 0), (0, 1, 1), (1, 0, 2)]]
X = sp.Matrix.vstack(U + V, U, V, V, W, V + W)
G0 = sp.eye(6)
G1 = sp.diag(
    sp.Rational(5, 4),
    sp.eye(2) - sp.ones(2) / 4 + sp.diag(0, 1) / 8,
    sp.eye(2) + sp.ones(2) / 4 - sp.diag(1, 0) / 8,
    sp.Rational(3, 4),
)


def delayed():
    """One full period, including the zero-delay comparison."""
    probes = [X, T * X]
    for _ in range(4):
        probes.append(2 * T * probes[-1] - probes[-2])
    return probes


def lines(g):
    # Reconstruct solely from four measured delay matrices and known cosines.
    mix = sp.Matrix(4, 4, lambda j, i: sp.chebyshevt(j, LINES[i]))
    returns = [X.T * g * y for y in delayed()[:4]]
    return [
        sum((a * r for a, r in zip(row, returns)), sp.zeros(3))
        for row in mix.inv().tolist()
    ]


def leverage(g):
    return [m.pinv() * m for m in lines(g)]


def test_delayed_returns_and_exact_leverage():
    assert G0.trace() == G1.trace()
    assert X.T * G0 * X == X.T * G1 * X
    assert X.T * G0 * T * X != X.T * G1 * T * X
    assert lines(G0) != lines(G1)
    assert leverage(G0) == leverage(G1)
    # Dropping a line violates the common support assumption.
    reduced = sp.diag(0, 1, 1, 1, 1, 1)
    assert sum(p.trace() for p in leverage(reduced)) == 5
    for g in (G0, G1):
        assert g.is_positive_definite and g * T == T * g
        probes = delayed()
        # Complete delay frame S in the g inner product. Averaging over
        # the six phases makes S commute with T, even in repeated blocks.
        frame = sum((y * y.T * g for y in probes), sp.zeros(6)) / 6
        assert frame * T == T * frame
        inverse = frame.inv()
        for x, rank, m, p in zip(LINES, RANKS, lines(g), leverage(g)):
            project = sp.diag(*(int(t == x) for t in T.diagonal()))
            assert m == X.T * g * project * X
            assert p == p.T == p**2 and p.trace() == rank
            # Each line's contribution to the time-averaged tight frame.
            measured = (
                sum((y.T * g * project * inverse * y for y in probes), sp.zeros(3)) / 6
            )
            assert measured == p


def test_local_clock_gain_and_derivative_bound():
    tau = (1.0, 2.0, 1.5)
    drift = (0.4, -0.1, 0.15)

    def heat(weights, s, drive):
        return sum(
            float(p[i, i]) * exp(-s * (acos(x) / (t * exp(drive * drift[i]))) ** 2)
            for x, p in zip(LINES, weights)
            for i, t in enumerate(tau)
        )

    p0, p1 = leverage(G0), leverage(G1)
    assert heat(p0, 0.2, 0) == heat(p1, 0.2, 0)
    assert abs(heat(p1, 0.2, 0.1) - heat(p0, 0.2, 0)) > 0.01
    d = sum(RANKS)
    for s in [1.0, 0.2, 1e-3, 1e-6]:
        assert 0 < heat(p1, s, 0) <= d
        slope = 0.0
        for x, p in zip(LINES, p1):
            for i, t in enumerate(tau):
                z = s * (acos(x) / t) ** 2
                slope += 2 * drift[i] * float(p[i, i]) * z * exp(-z)
        step = 1e-5
        finite = (heat(p1, s, step) - heat(p1, s, -step)) / (2 * step)
        assert isclose(slope, finite, abs_tol=2e-10)
        assert abs(slope) <= (2 / e) * d * max(map(abs, drift))
