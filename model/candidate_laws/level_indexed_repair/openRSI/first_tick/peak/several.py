"""Integer check for the bound with several jumps at 1 <= lambda <= 3."""

from math import comb, factorial
from fractions import Fraction as Q


def coefficients():
    # P = 23040 * (sum lambda^j/j! - 4(w+T)(1-w/2)^2)
    # W = 24(w+T) = lambda^2 (3a^2 + 4lambda + 2(3-lambda)(3a^2-2a+1)).
    W = {(2, 0): 6, (2, 1): -12, (2, 2): 21, (3, 0): 2, (3, 1): 4, (3, 2): -6}
    p = {(i, 0): 23040 // factorial(i) for i in range(7)}
    # Subtract 15 W (16 - lambda^2 a^2)^2.
    for (i, j), v in W.items():
        for k, scale in enumerate((256, -32, 1)):
            key = i + 2 * k, j + 2 * k
            p[key] = p.get(key, 0) - 15 * v * scale
    # lambda = (1+3x)/(1+x), a = y/(1+y).
    # Clear the denominator (1+x)^7 (1+y)^6.
    out = [[0] * 7 for _ in range(8)]
    for (i, j), v in p.items():
        for h in range(i + 1):
            for k in range(7 - i + 1):
                for ell in range(6 - j + 1):
                    out[h + k][j + ell] += (
                        v * comb(i, h) * 3**h * comb(7 - i, k) * comb(6 - j, ell)
                    )
    return out


def check():
    out = coefficients()
    assert min(map(min, out)) == out[2][6] == 3783
    assert Q(32, 27) * Q(101, 100) ** 3 < sum(
        Q(1, 5) ** i / factorial(i) for i in range(4)
    )
    assert sum(Q(7, 10) ** i / factorial(i) for i in range(4)) > 2
    assert Q(7, 5) ** 2 < 2
    assert Q(9, 2) / Q(8, 3) ** 3 < Q(1, 4)
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for row in check():
        print(*row)
