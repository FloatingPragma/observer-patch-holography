"""Fixed-point proof of a bound on missed occupations during the common ramp."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial, isqrt

from ..flux_turns.confinement import rate_limits
from .ramp import LENGTH

UNIT = 1 << 64
ORDER = 32


def inputs():
    """Enumerate pitches by their cosines with multiplicities, independent of the FFT order."""
    g0, g1 = rate_limits()
    g = int(g0*UNIT)
    if g != int(g1*UNIT):
        raise ValueError("Increase the precision of the neutral reference")
    root = isqrt(5*UNIT**2)
    offsets = [(UNIT+root)//4, (root-UNIT)//4, UNIT//4, UNIT//6]
    blocks = Counter()
    for c in product((-1, 0, 1), repeat=3):
        directions = c.count(0)
        mult = 2**directions
        u = 3-sum(c)
        b = g*isqrt((u*u+directions)*UNIT**2)//(3*UNIT)
        for t, n in zip(offsets, (2, 2, 8, 18), strict=True):
            for signed in (t, -t):
                blocks[g*(UNIT+signed)//UNIT, b] += mult*n
        blocks[g, g*u//3] += mult*60
    return blocks


def scale(j):
    a = 2*j+1
    d = 2*LENGTH
    return UNIT*a**3*(10*d*d-15*a*d+6*a*a)//d**5


def leakage(m, b, levels):
    """Integer Horner evaluation and a bound on the final positive component."""
    if b == 0:
        return 0
    x, y, z, t = 0, 0, UNIT, 0
    for level in levels:
        v = b*level//UNIT
        a, c, d, f = x, y, z, t
        for k in range(ORDER, 0, -1):
            q = k*UNIT
            a, c, d, f = (x+(m*c+v*f)//q, y-(m*a+v*d)//q,
                          z+(v*c-m*f)//q, t-(v*a-m*d)//q)
        x, y, z, t = a, c, d, f
    e = isqrt(m*m+b*b)
    den = isqrt(2*e*(e+m))
    if den < UNIT//4:
        raise ValueError("The projection error needs a larger allowance")
    re, im = (e+m)*x+b*z, (e+m)*y+b*t
    ratio = (isqrt(re*re+im*im)+1)//den+1
    return ratio+128*LENGTH+1024


@lru_cache(maxsize=1)
def check():
    if (3**(ORDER+1)*UNIT >= factorial(ORDER+1)
            or 128*LENGTH+1024 >= UNIT or LENGTH != 2048):
        raise ValueError("Taylor or accumulated error allowance exceeded")
    levels = [scale(j) for j in range(LENGTH)]
    counts = inputs()
    if sum(counts.values()) != 7680:
        raise ValueError("The full charge inventory was not covered")
    total = sum(n*leakage(m, b, levels)**2 for (m, b), n in counts.items())
    if total*10**10 >= UNIT**2:
        raise ValueError("The common ramp missed the requested precision")
    return Fraction(total, UNIT**2)
