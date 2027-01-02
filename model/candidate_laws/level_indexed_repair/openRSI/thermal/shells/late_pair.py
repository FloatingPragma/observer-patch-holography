"""Rational enclosures for LATE_PAIR.md. Run python3 -IBS late_pair.py."""

from fractions import Fraction as Q
from math import factorial


def trig(x, k):
    """Enclose cos (k=0) or sin (k=1) by consecutive alternating sums."""
    assert 0 < x < 4 and k in (0, 1)
    # Only the omitted tail needs decreasing term magnitudes.
    terms = [(-1) ** j * x ** (2 * j + k) / factorial(2 * j + k) for j in range(16)]
    return sum(terms), sum(terms[:-1])


def trial(x):
    """Bounds on squared overlap loss and mean phase of the RESETS trial."""
    s, S = trig(x / 2, 1)
    c, C = trig(x / 2, 0)
    assert 0 < s < S and 0 < c < C
    d, D = x * c / S - 1, x * C / s - 1
    assert -1 < d < D < 0
    p, P = -D / (1 - D), -d / (1 - d)
    assert 0 < p < P < Q(1, 2)
    return 4 * p * (1 - p) * s**2, 4 * P * (1 - P) * S**2, p * x, P * x


def check():
    # In (3,4) sine changes sign only at pi.
    lo, hi = Q("3.14159265358979"), Q("3.14159265358980")
    assert trig(lo, 1)[0] > 0 > trig(hi, 1)[1]
    early = (0, 1, 2, 3, 4, 6)
    assert {(5 - i) % 7 for i in early} == set(range(1, 7))
    assert {j - i for i in early for j in early if j > i} == set(range(1, 7))

    # The six excited clusters cancel the ground cross moment. At their
    # limiting common mean, the swapped phase pair has squared mean a2.
    cross = Q(-1, 6)
    a2 = (1 + cross) / 2
    assert 1 + 6 * cross == 0 and a2 == Q(5, 12)
    assert 2 + 2 + 6 * 4 * a2 == 7 * 2
    assert (1 + hi) ** 2 + 1 < 12**2 * a2
    c = trig(Q("0.86912220300"), 0)[0]
    C = trig(Q("0.86912220301"), 0)[1]
    assert c > C > 0 and c**2 > a2 > C**2

    # On this branch x*cot(x/2) decreases, so p, loss and p*x increase.
    left, right = Q("2.57089985899"), Q("2.57089985900")
    assert 0 < left < right < lo
    _, loss_upper, f_lower, _ = trial(left)
    loss_lower, _, _, f_upper = trial(right)
    assert loss_upper < 1 - a2 < loss_lower
    lower, upper = 6 * f_lower / hi, 6 * f_upper / lo
    assert Q("0.96883") < Q("0.9688381930") < lower < upper
    assert upper < Q("0.9688381932") < Q("0.96885")
    print("Unrestricted seven-slot coefficient in (0.9688381930, 0.9688381932).")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
