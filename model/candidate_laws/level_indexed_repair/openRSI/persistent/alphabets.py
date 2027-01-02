"""Exact checks of the sufficient lengths and small controls for ALPHABETS.md."""

from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import lcm, pi, sqrt


def threshold(s, D):
    # No need to construct any path at the sufficient length.
    delta = F(1, 2 * D**2)
    t = 256 * D**7
    T = s * t
    B = (32 * T * D**5) ** 2 * T
    zeta = F(1, 32 * T * D**5)
    assert zeta**2 == F(T, B)
    e = 4 * D**2 * zeta
    assert T * D * e + 2 * e**2 <= delta
    assert 4 / (t * delta**2) == delta / (8 * D)
    gap = delta / (8 * D)
    assert gap**2 == F(1, 256 * D**6)
    w = 2048 * D**7
    assert w * gap**2 / 2 == 4 * D
    gamma = F(1, 4 * D)
    R = w * B * t
    S = s * R
    J = (16 * D**2 * S / gamma**2) ** 2 * S
    assert J.denominator == 1
    xi_sq = 16 * D**3 * S / (J * gamma**2)
    assert (4 * S) ** 2 * xi_sq <= gamma**2
    # sqrt(1/D+gamma) + 2 gamma <= (3/2 + 1/2)/sqrt(D).
    assert (F(1, D) + gamma) * D <= F(9, 4)
    assert (2 * gamma) ** 2 * D <= F(1, 4)
    return int(J) * R


def numerical_inequalities():
    for D in range(2, 101):
        for s in (1, 2, 7):
            bound = threshold(s, D)
            assert bound >= 1
    for a in range(4, 101):
        b = a + 1
        D = a * b
        assert D == lcm(a, b)
        r = max(4, a, threshold(2, D))
        # The loss in the old lower bound is exactly 1/a here.
        H = r * a + (r - 1) * b
        assert max(F(b, D), min(F(1, 4), F(b, 8 * H))) == F(1, a)
        assert 12**2 * b <= (18 - 4) ** 2 * a
        assert 64 * b <= D**2
    print("Digits in the sufficient length at a=4", len(str(threshold(2, 20))))


def dot(u, v):
    return sum(x.conjugate() * y for x, y in zip(u, v, strict=True))


def basis(d):
    return [[int(i == j) for j in range(d)] for i in range(d)]


def fourier(rows):
    n = len(rows)
    return [
        [
            sum(exp(2j * pi * i * j / n) * x for j, x in enumerate(col)) / sqrt(n)
            for col in zip(*rows, strict=True)
        ]
        for i in range(n)
    ]


def project(vectors, v):
    return [sum(dot(w, v) * w[i] for w in vectors) for i in range(len(v))]


def score(u, v, measurements):
    terms = [u]
    for choices in measurements:
        terms = [project(group, z) for z in terms for group in choices]
    assert abs(sum(dot(z, z) for z in terms) - 1) < 1e-10
    return sum(abs(dot(v, w)) for w in terms) / sqrt(len(terms))


def strings():
    # One 2,3 pair attains 1/sqrt(3). The limiting 1/sqrt(6)
    # would be false as an upper bound for arbitrary short lists.
    rows = basis(3)
    first = [rows[:1], rows[1:]]
    second = [[v] for v in fourier(rows)]
    got = score([1 / sqrt(2), 1 / sqrt(2), 0], rows[0], [first, second])
    assert abs(got**2 - F(1, 3)) < 1e-12 and got**2 > F(1, 6)

    # Complete groups as in Lemma 3. No restriction on measurement ranks.
    for shape in [(2, 3), (2, 3, 2, 3), (2, 3, 2, 3, 2, 3), (4, 2, 4), (3, 4)]:
        d = lcm(*shape)
        rows = basis(d)
        entry = rows[0]
        measurements = []
        for n in shape:
            rows = [f for i in range(0, d, n) for f in fourier(rows[i : i + n])]
            measurements.append([rows[b::n] for b in range(n)])
        value = score(entry, fourier(rows)[0], measurements)
        assert abs(value**2 - 1 / d) < 1e-10
    print("One pair exceeds the limiting norm. Five flat-string controls passed.")


def projection_test():
    # Project a rank-two sector in dimension three onto a nearby invariant one.
    # The measurement basis is e0, c e1 + s e2, -s e1 + c e2.
    for m in (8, 32, 100):
        c, s = F(m * m - 1, m * m + 1), F(2 * m, m * m + 1)
        assert c * c + s * s == 1
        # Matrices of Q, Phi(Q), Q' in the measurement basis.
        Q = [[1, 0, 0], [0, c * c, -c * s], [0, -c * s, s * s]]
        X = [[Q[i][i] if i == j else 0 for j in range(3)] for i in range(3)]
        rounded = [
            [int(i == j and X[i][i] >= F(1, 2)) for j in range(3)] for i in range(3)
        ]

        def dist(x, y):
            return sum((x[i][j] - y[i][j]) ** 2 for i, j in product(range(3), repeat=2))

        loss = dist(X, Q)
        assert (
            loss == sum(X[i][i] * (1 - X[i][i]) for i in range(3)) == 2 * c * c * s * s
        )
        assert dist(X, rounded) <= loss and dist(rounded, Q) <= 4 * loss
        # The high projection below the LCM has rank 2, incompatible with 3.
        assert all(abs(F(i, 2) - F(1, 3)) >= F(1, 6) for i in range(3))
    print("Three exact projection and rounding controls passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    numerical_inequalities()
    strings()
    projection_test()
