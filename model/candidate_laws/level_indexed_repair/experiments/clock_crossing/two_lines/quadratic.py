"""Exact minimax certificate on the measured finite grids, in Q(sqrt(5))."""

from itertools import product


def square(a, b):
    return a*a + 5*b*b, 2*a*b


def nonnegative(a, b):
    if b < 0:
        return a >= 0 and a*a >= 5*b*b
    return a >= 0 or a*a <= 5*b*b


def check(equal=False):
    # e = (a + b sqrt(5))/d. Compare the squares after proving positivity.
    a, b, d = (47, -21, 2) if equal else (-46, 30, 149)
    assert nonnegative(a, b) and nonnegative(d-a, -b)
    cases = 0
    for n, x, p, y in product(range(1, 6), range(-2, 3), range(1, 6), range(-2, 3)):
        if abs(x) >= n or abs(y) >= p or (equal and n != p):
            continue
        target2 = (n*n-x*x)*(p*p-y*y)
        if equal:
            # 8d(1-e)(n²-(x²+y²)/2)
            v = 4*(2*n*n-x*x-y*y)
            q, r = (d-a)*v, -b*v
        else:
            # 8d Q = 8d np - 4d(x²+y²) + de times the following integer.
            v = 5*(n*n+p*p)-18*n*p+14*(x*x+y*y)
            q, r = 8*d*n*p-4*d*(x*x+y*y)+a*v, b*v
        assert nonnegative(q, r)
        aa, bb = square(q, r)
        for sign in (-1, 1):
            u, w = square(8*(d+sign*a), 8*sign*b)
            assert nonnegative(sign*(u*target2-aa), sign*(w*target2-bb))
        cases += 1
    return cases
