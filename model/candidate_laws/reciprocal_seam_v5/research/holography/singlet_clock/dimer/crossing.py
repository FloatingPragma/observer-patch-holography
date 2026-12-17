"""Exact current doublet at zero electric price and its first-order splitting."""

from collections import defaultdict
from functools import lru_cache

from sympy import I, Matrix, Rational, conjugate, diag, expand, eye, sqrt, symbols, zeros

# a is the inverse exchange rate, b the number of spectator counts in a list.
a, b = symbols("a b", real=True)
Z = (3-4*I)/5
S = (-1/sqrt(5), 1/sqrt(5))


@lru_cache(maxsize=None)
def mode(s, p, r):
    """Amplitude at parity p and signed separation r, before division by sqrt(10)."""
    if r < 0:
        return (-1 if (p+r)//2 % 2 else 1)*mode(s, (p+r) % 2, -r)
    if r == 0:
        return 0
    if r == 1:
        return (1, (-1+2*I)*s)[p]
    if r == 2:
        return ((1+s+I*(1+3*s))/2, (-1+s-I*(1-3*s))/2)[p]
    return expand(I*s*mode(s, p, r-2))


def visit(parity, x, y):
    """Value and h derivative of one visit with its wait, evaluated at h=0."""
    hold, move = (1-I)/2, (1+I)/2
    i = x+(1 if x % 2 == parity else -1)
    j = y+(1 if y % 2 == parity else -1)
    for u, z in ((x, hold), (i, move)):
        dz = -I*(1+b*(u % 2))*z
        if u == x:
            dz += (-1)**(x % 2)*I*a*hold
        if i == y:
            yield u, x+y-u, z, dz
        else:
            yield u, y, z*hold, dz*hold
            yield u, j, z*move, dz*move


@lru_cache(maxsize=None)
def kernel(p, r):
    """Return, translation derivative and electric derivative at the crossing."""
    terms = defaultdict(lambda: zeros(3, 1))
    for x, y, z, dz in visit(0, p, p+r):
        for u, v, t, dt in visit(1, x, y):
            d = u//2
            sign = 1 if d == 0 else -1
            terms[u % 2, v-u-r] += sign*Matrix([z*t, -I*d*z*t, dz*t+z*dt])
    return tuple((q, dr, value.expand()) for (q, dr), value in terms.items())


def terms(p, r):
    return kernel(p, r if abs(r) <= 3 else 4+r % 2)


def eigenvectors():
    """Beyond six the equation repeats up to the two-step geometric factor."""
    for s in S:
        out = defaultdict(int)
        for r in range(-10, 11):
            if not r:
                continue
            for p in (0, 1):
                for q, dr, v in terms(p, r):
                    out[q, r+dr] += v[0]*mode(s, p, r)
        for r in range(-6, 7):
            for p in (0, 1):
                assert expand(out[p, r]-Z*mode(s, p, r)) == 0


def project():
    """Sum both infinite tails exactly, using the common ratio beyond four."""
    gram, momentum, price, even = (zeros(2) for _ in range(4))
    for i, s in enumerate(S):
        for j, t in enumerate(S):
            for r in range(-6, 7):
                if not r:
                    continue
                copies = 1 if abs(r) <= 4 else 1/(1-s*t)
                for p in (0, 1):
                    weight = Rational(1, 10)*copies*mode(t, p, r)
                    overlap = weight*conjugate(mode(s, p, r))
                    gram[i, j] += overlap
                    if p == 0:
                        even[i, j] += overlap
                    for q, dr, v in terms(p, r):
                        factor = weight*I*conjugate(Z*mode(s, q, r+dr))
                        momentum[i, j] += factor*v[1]
                        price[i, j] += factor*v[2]
    return tuple(m.expand() for m in (gram, momentum, price, even))


def verify():
    eigenvectors()
    gram, momentum, price, even = project()
    assert gram == eye(2)
    assert momentum == diag(*S)
    coupling = (b+2*a)*sqrt(5)/15
    assert price == ((2+b)*eye(2)+coupling*Matrix([[0, -I], [I, 0]])).expand()
    assert even == (eye(2)/2+momentum/2-sqrt(5)*Matrix([[0, -I], [I, 0]])/30).expand()
    return even


if __name__ == "__main__":
    print(verify())
