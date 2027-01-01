"""Arithmetic of a possible modular clock. No intermediate detector record is supplied."""

from cmath import exp
from fractions import Fraction
from math import cos, gcd, log, pi, sin
from pathlib import Path
from runpy import run_path
import sys

W = run_path(str(Path(__file__).with_name("winding.py")))


def price(n, total):
    """Enclose the sharp trace distance in millionths with integer arithmetic."""
    # The common ratio solves r**total = 27. Each upper tail increases with r.
    unit = 10**12
    low, high = unit, 2*unit
    target = 27*unit**total
    while low+1 < high:
        mid = (low+high)//2
        if mid**total < target:
            low = mid
        else:
            high = mid
    assert low**total < target <= high**total
    bounds = []
    for r in (low, high):
        weights = [r**j * unit**(n-1-j) for j in range(n)]
        norm = sum(weights)
        tail = 0
        choices = []
        for k, item in enumerate(reversed(weights), 1):
            tail += item
            choices.append((n*tail-k*norm, k))
        gap, rank = max(choices)
        bounds.append((10**6*gap//(n*norm), rank))
    assert bounds[0] == bounds[1]
    return bounds[0]


def check_turn(n, total, advance, h):
    """Check all measured steps, including the wrap, in units of one full turn."""
    for j, paid in enumerate(advance):
        for k in range(3):
            assert Fraction(k*paid, 3) + Fraction(k*(h[(j+1) % n]-h[j]), 3*n) == (
                Fraction(k*total, 3*n))
    assert len({(3*a+k*total) % (3*n) for a in range(n) for k in range(3)}) == 3*n


def half(n, total):
    """Compare two logarithms of the same shift on a sharp joint position."""
    size = 3*n
    step = (total/n)*2*pi/(3*log(3))
    outcomes = []
    for branch in (False, True):
        # Move each odd memory mode by a whole turn for all three dial levels.
        roots = []
        for a in range(n):
            for k in range(3):
                log_weight = (k+3*(a+n*int(branch and a % 2))/total)*log(3)
                mode = (3*a+k*total) % size
                value = exp(0.5j*step*log_weight)
                assert abs(value**2-exp(2j*pi*mode/size)) < 1e-12
                roots.append((mode, value))
        probability = [abs(sum(v*exp(-2j*pi*m*j/size) for m, v in roots)/size)**2
                       for j in range(size)]
        assert abs(sum(probability)-1) < 1e-12
        assert all(abs(q-probability[(1-j) % size]) < 1e-12
                   for j, q in enumerate(probability))
        memory = [sum(probability[j::n]) for j in range(n)]
        if n % 2 == 0:
            assert abs(sum(memory[::2])-0.5) < 1e-12
            trig = cos if branch else sin
            expected = 2/(n*trig(pi/(2*n)))**2
            measured = memory[0]+memory[1]
        else:
            expected = 1.0 if branch else 1/n**2
            measured = memory[(n+1)//2]
        assert abs(measured-expected) < 1e-12
        outcomes.append(measured)
    return tuple(outcomes)


def check():
    seen = set()
    for row in W["archive"]():
        books, _ = W["R"]["tickets"](row, row)
        for u in W["G"]["ENDS"]:
            _, _, _, advance, h = W["instrument"](books[u], u, W["HOLD"])
            n, total = len(advance), sum(advance)
            assert gcd(total, 3*n) == 1
            check_turn(n, total, advance, h)
            seen.add((n, total))
    return {n: (price(n, c), half(n, c)) for n, c in sorted(seen)}


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
