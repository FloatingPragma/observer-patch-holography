"""Rational certificates for the sharp exit tests in DISCRIMINATION.md."""

from fractions import Fraction as F
from functools import cache


def linear(*terms):
    """Enclose a signed linear combination of intervals."""
    return tuple(
        sum(scale * interval[i if scale >= 0 else 1 - i] for scale, interval in terms)
        for i in (0, 1)
    )


@cache
def log_unit(x):
    """For 1 <= x <= 2, sum 2 atanh((x-1)/(x+1)) and bound the tail."""
    assert 1 <= x <= 2
    u = (F(x) - 1) / (x + 1)
    lo = 2 * sum(u**j / j for j in range(1, 41, 2))
    return lo, lo + 2 * u**41 / (41 * (1 - u**2))


B = log_unit(2)
LOG3 = linear((1, B), (1, log_unit(F(3, 2))))
T = linear((F(5, 2), B), (-F(3, 2), LOG3))
DELTA = F(3, 55)


def log_inverse(x):
    assert 0 < x <= 1
    k = 0
    while 2 * x < 1:
        k += 1
        x *= 2
    return linear((k, B), (1, log_unit(1 / x)))


@cache
def h(x):
    return linear((x, log_inverse(x)), (1 - x, log_inverse(1 - x)))


def root(left, right, entropy, linear_term, target):
    """Bracket entropy*h(x)+linear_term*x*log(2)=target*t on the increasing branch."""
    lo, hi = F(left), F(right)
    assert 0 < lo < hi < F(1, 2)
    assert entropy > 0 and linear_term >= 0

    def gap(x):
        return linear((entropy, h(x)), (linear_term * x, B), (-target, T))

    assert gap(lo)[1] < 0 < gap(hi)[0]
    return lo, hi


def between(left, interval, right):
    assert F(left) < interval[0] <= interval[1] < F(right)


def main():
    # Each root suffices for the corresponding monotone inequalities.
    p, P = root("0.05046451739", "0.05046451740", 1, 4, 4)
    r, R = root("0.00776668585", "0.00776668586", 7, 4, 4)
    u, U = root("0.10681217521", "0.10681217522", 1, 0, 4)
    a, A = root("0.01671167040", "0.01671167041", 1, 0, 1)
    assert P < U and R < U

    # For each use of the common-symbol test, rule out distinct largest atoms.
    z_max = (
        T[1] + 3 * h(P)[1] / 4,
        T[1] + 3 * h(R)[1] / 4,
        4 * T[1],
    )
    assert max(z_max) < h((1 - U) / 2)[0]
    assert h(U)[1] < B[0]

    quantum = linear((1 - DELTA, B))
    between("0.65533915", quantum, "0.65533916")
    y = h(p)[0], h(P)[1]
    classical = linear((1, quantum), ((1 - DELTA) / 2, y))
    between("0.74982822", classical, "0.74982823")
    between("0.52523", ((1 + p) / 2, (1 + P) / 2), "0.52524")
    assert (1 + U) / 2 < F("0.55341")

    # Within the one-drive tolerance, even an imperfect exit can separate models.
    tolerance = h(r)[0] / 2, h(R)[1] / 2
    between("0.02273316", tolerance, "0.02273317")
    assert F("0.014") + h(F("0.001"))[1] < tolerance[0]

    # The pure overlap is 1-2a at the fourth root. Its arm distance increases
    # with a. A noisy classical exit exactly matches the fair success rate.
    d, D = F("0.256377771"), F("0.256377773")
    assert d**2 < 4 * a * (1 - a) < 4 * A * (1 - A) < D**2
    between("0.62818", ((1 + d) / 2, (1 + D) / 2), "0.62819")
    arm = h((1 - D) / 2)[0], h((1 - d) / 2)[1]
    exit_entropy = linear((4, B), (-4, T), (-3, arm))
    between("0.45305", exit_entropy, "0.45306")
    assert 0 < exit_entropy[0] < exit_entropy[1] < B[0]
    print(
        "Sharp conditional and one-drive bounds, exit errors and fair guesses verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
