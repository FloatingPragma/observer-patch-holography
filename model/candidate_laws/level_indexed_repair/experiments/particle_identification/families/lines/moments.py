"""Exact positive-measure line-count certificate from seven real autocorrelations."""

from fractions import Fraction as F
from math import comb


def powers(cosines):
    """From C_j = integral cos(j theta) to mu_j = integral cos(theta)**j."""
    assert len(cosines) == 7 and cosines[0] == 1
    return [
        sum(F(comb(k, j), 2**k) * cosines[abs(k - 2 * j)] for j in range(k + 1))
        for k in range(7)
    ]


def least_cubic(mu):
    # Positive normal-equation pivots check the three-dimensional Gram matrix.
    rows = [[F(mu[i + j]) for j in range(3)] + [-mu[i + 3]] for i in range(3)]
    for j in range(3):
        assert rows[j][j] > 0, "The first three modes must be independent"
        pivot = rows[j][j]
        rows[j] = [x / pivot for x in rows[j]]
        for i in range(3):
            if i != j:
                gain = rows[i][j]
                rows[i] = [x - gain * z for x, z in zip(rows[i], rows[j], strict=True)]
    return [row[-1] for row in rows] + [F(1)]


def square(poly):
    coeff = [F(0)] * (2 * len(poly) - 1)
    for i, a in enumerate(poly):
        for j, b in enumerate(poly):
            coeff[i + j] += a * b
    return coeff


def trial(odd):
    law = [(F(j - 3, 4), F(comb(6, j), 32)) for j in range(7) if j % 2 == odd]
    result = [F(0)] * 7
    for x, w in law:
        modes = [F(1), x]
        for k in range(2, 7):
            modes.append(2 * x * modes[-1] - modes[-2])
        result = [a + w * t for a, t in zip(result, modes, strict=True)]
    assert sum(w for x, w in law) == 1
    return law, result


def main():
    even, c4 = trial(0)
    odd, c3 = trial(1)
    assert c4[:6] == c3[:6] and c4[6] - c3[6] == F(45, 256)
    mus = [powers(c) for c in (c3, c4)]
    poly = least_cubic(mus[0])
    assert least_cubic(mus[1]) == poly == [0, F(-1, 4), 0, 1]
    holds = []
    for dist, mu in zip((odd, even), mus, strict=True):
        assert [sum(w * x**k for x, w in dist) for k in range(7)] == mu
        eta = sum(a * m for a, m in zip(square(poly), mu, strict=True))
        assert eta == sum(
            w * sum(a * x**k for k, a in enumerate(poly)) ** 2 for x, w in dist
        )
        holds.append(eta)
    assert holds == [0, F(45, 8192)]

    # For |x| within [1/8,3/8], x/4-x**3 has just one interior
    # turning point, a maximum. Beyond 5/8, x**3-x/4 increases.
    def abs_p(x):
        return abs(x**3 - x / 4)

    boundary = min(abs_p(F(a, 8)) for a in (1, 3, 5))
    assert boundary == F(15, 512)
    assert F(1, 10**6) / boundary**2 < F(117, 100000)
    print("Cosine readings through C5:", ", ".join(map(str, c3[:6])))
    print("Held C6 for three and four lines:", c3[6], c4[6], "gap", c4[6] - c3[6])
    print("Cubic x^3 - x/4; held squared residuals:", *holds)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
