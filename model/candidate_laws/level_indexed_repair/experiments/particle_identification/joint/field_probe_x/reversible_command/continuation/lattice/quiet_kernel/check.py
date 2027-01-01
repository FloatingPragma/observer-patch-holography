"""Compare N's two measured decays with the separated quiet scalar kernel."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path


def check_modes():
    # The reader checks every triple count and the payments on both mountings.
    held = run_path(str(Path(__file__).resolve().parents[1] / "same_clock/held.py"))
    first, second = held["correlations"]()
    r, s = first[1], second[1]
    assert r == F(7, 16) and s == F(1, 16)
    assert first == (1, r, r * r) and second == (1, s, s * s)

    # Independent continuation. C_k/C_1 interpolates between r^(k-1) and s^(k-1).
    def p(a):
        return (128 * a - 7) * (1 - a) ** 2 - 256 * a**2

    def q(a):
        return (114 * a - 7) * (1 - 2 * a) ** 2 - 512 * a**3

    for a in (r, s):
        assert F(128 * a - 7, 256) == a**2
        assert F(114 * a - 7, 512) == a**3
        assert p(a) < 0
    assert p(F(1, 8)) > 0 > p(F(1, 4))
    # Four distinct inputs certify equality of these cubic polynomials.
    for a in (s, F(1, 8), F(1, 4), r):
        assert q(a) - p(a) == a**2 * (35 - 184 * a)
    assert p(F(35, 184)) == F(1645399, 778688)
    print("N, two measured lags", first, second)
    print("Four cuts exclude each pure mode. Five exclude every mixture.")


def determinant(cov):
    # Early cuts in order, late ones reversed.
    (a, b, c), (d, e, f), (g, h, i) = [
        [abs(cov(u, v)) for v in (5, 4, 3)] for u in range(3)
    ]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def controls():
    # Uneven clock readings and changing gains, both with rational square roots.
    m = (20, 16, 13, 8, 5, 1)
    gain = (2, 7, 1, 4, 2, 3)

    def distance(i, j):
        return F(m[i] ** 2 - m[j] ** 2, m[i] * m[j] * gain[i] * gain[j])

    def kernel(i, j):
        return -1 / distance(i, j) ** 2

    for i, j, k, last in combinations(range(6), 4):
        assert distance(i, k) * distance(j, last) == (
            distance(i, j) * distance(k, last) + distance(i, last) * distance(j, k)
        )
    assert determinant(kernel) > 0

    def mix(i, j):
        return gain[i] * gain[j] * (F(7, 16) ** (j - i) + 3 * F(1, 16) ** (j - i))

    assert determinant(mix) == 0
    print("Uneven quiet control passed all 15 quadruples and the six-cut test.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_modes()
    controls()
