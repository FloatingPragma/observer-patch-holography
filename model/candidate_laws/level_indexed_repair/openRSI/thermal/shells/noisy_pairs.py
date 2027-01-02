"""Exact checks for NOISY_PAIRS.md. Run python3 -IBS noisy_pairs.py."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI_LO, PI_HI = Q("3.14159265"), Q("3.14159266")
LIMITS = {6: Q(".813"), 7: Q(".901"), 8: Q(".698"), 9: Q(".758")}


def arctan(q, n):
    return sum(Q((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(n))


def check_pi():
    # Machin's identity and alternating series bounds.
    assert PI_LO < 16 * arctan(5, 8) - 4 * arctan(239, 9)
    assert 16 * arctan(5, 9) - 4 * arctan(239, 8) < PI_HI


def cot_bounds(k, n):
    """Enclose cot(k*pi/n), reflecting into the first quadrant."""
    if 2 * k > n:
        lo, hi = cot_bounds(n - k, n)
        return -hi, -lo
    if 2 * k == n:
        return Q(0), Q(0)
    x = PI_LO * k / n
    # Taylor polynomials through degree 20. Derivatives cost at most one.
    err = (PI_HI - PI_LO) * k / n + x**21 / factorial(21)
    terms = [(-1) ** (i // 2) * x**i / factorial(i) for i in range(21)]
    cosine, sine = sum(terms[::2]), sum(terms[1::2])
    assert min(sine, cosine) > err
    return (cosine - err) / (sine + err), (cosine + err) / (sine - err)


def frobenius(n, slots):
    """Enclose sum (a_k^2+b_k^2)/(2 m_k) over the observed lags."""
    pairs = Counter(j - i for i, j in combinations(slots, 2))
    assert set(pairs) == set(range(1, n))
    bound = 0
    for k, count in pairs.items():
        cot = cot_bounds(k, n)
        a = [-2 * pi * (n - k) / n**2 for pi in (PI_LO, PI_HI)]
        b = [u * v - Q(2, n) for u in a for v in cot]
        joint = max(map(abs, a)) ** 2 + max(map(abs, b)) ** 2
        # Round up to keep denominators small across different lags.
        scale = 10**10
        bound += Q(1 + int(scale * joint), 2 * count * scale)
    assert bound < LIMITS[n] ** 2


def root_hi(x):
    return Q(isqrt(int(x * 10**20)) + 1, 10**10)


def penalty(n, error):
    return LIMITS[n] * (2 * root_hi(8 * error) + 8 * error)


def unit_gaps(p):
    n = p + 2
    first = [0, 1, 2, 3, 4, p - 1]
    frobenius(p, first)
    frobenius(n, first + [p, p + 1])
    error = Q(1, 1000 if p == 6 else 2000)
    assert penalty(n, error) < PI_LO * (Q(1, p) - Q(1, n))
    # A Fourier clock with amplitudes proportional to 1/(q+j).
    q = 59 if p == 6 else 89
    amplitudes = [Q(1, q + j) for j in range(n)]
    norm = sum(a**2 for a in amplitudes)
    miss = 1 - sum(amplitudes) ** 2 / (n * norm)
    cost = 2 * sum(j * a**2 for j, a in enumerate(amplitudes)) / (n * norm)
    assert cost < Q(p - 1, p)
    assert error < miss < (Q(".001347") if p == 6 else Q(".000772"))
    print("Unit gaps, p =", p, "excluded error ceiling", error, "control q =", q)


def finite_wait(p):
    # Last stop by 10 steps, hence K=max(10/2,2p/pi)=5.
    assert 2 * p < 5 * PI_LO
    error = Q(1, 10**8)
    low = Q(1414, 1000) if p == 6 else Q(999, 1000)
    assert low**2 < 8 - p - 8 * error
    deficit = low - root_hi(8 * error)
    assert deficit > 0
    extra = 2 * deficit**2 / (3 * PI_HI * 8 * 25) - penalty(p, error)
    assert extra > (Q(".0016") if p == 6 else Q(".0005"))
    print("Last stop by 10, p =", p, "earlier minimum excluded at error", error)


def check():
    # Recheck the two signed-pair lists, their distinctness and the dates.
    run_path(str(HERE / "next_pair.py"))["check"]()
    check_pi()
    for p in (6, 7):
        unit_gaps(p)
        finite_wait(p)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
