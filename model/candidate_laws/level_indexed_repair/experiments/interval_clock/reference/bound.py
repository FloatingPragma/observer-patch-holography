"""Arithmetic checks for the sharp and imperfect hand bounds.

The finite matrix argument is in BOUND.md. The examples below are
calibration controls, not additional measurements.
"""

from fractions import Fraction as F
from itertools import product


def check():
    # Project onto spectral triples for the printed increment. A common
    # scale cancels. Allow two hidden levels in each phase, both possible
    # orders, nonconsecutive logarithms and repeated eigenvalues.
    spectra = [
        list(product([F(3)**(j+3*k) for k in (-1, 0, 1)], repeat=2))
        for j in range(3)
    ]
    tested = 0
    best = F(0)
    for blocks in product(*spectra):
        ordered = [sorted(block, reverse=True) for block in blocks]
        # At each rank the positive phase block of the marked part
        # can have at most the smallest of the three eigenvalues.
        common, total = 0, 0
        for line in zip(*ordered, strict=True):
            low, middle, high = sorted(line)
            assert middle >= 3*low and high >= 3*middle
            common += 3*low
            total += sum(line)
        assert 13*common <= 3*total
        best = max(best, common/total)
        tested += 1
    assert best == F(3, 13)

    # In the Fourier example sum powers of a primitive third root.
    # The phase preparation j at time step m has amplitude
    # (1/3) sum_r omega**(r*(j+m-k)) in detector k.
    for j, k, m in product(range(3), repeat=3):
        exponents = [r*(j+m-k) % 3 for r in range(3)]
        reduced = [exponents.count(i)-exponents.count(2) for i in range(2)]
        assert reduced == ([3, 0] if k == (j+m) % 3 else [0, 0])

    # The reference minus the marked part is positive, of trace 10/13.
    remainder = [F(n-1, 13) for n in (1, 3, 9)]
    assert min(remainder) == 0 and sum(remainder) == 1-best
    # log 3 = 2 atanh(1/2), using a strict partial sum and pi < 22/7.
    log_lower = sum(F(1, (2*k+1)*4**k) for k in range(4))
    t_cap = 2*F(22, 7)/(3*log_lower)
    assert t_cap < F(191, 100)
    assert 1/(2+4*t_cap**2) > F(6, 100)
    assert 1/(3+8*t_cap**2) > F(3, 100)
    return tested, best


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
