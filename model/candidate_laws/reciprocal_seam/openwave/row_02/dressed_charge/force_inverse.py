"""Signed drift at 21 records for the compensated nine-site electric guide.

H = -A/2 + m Gamma + X/6, X = diag(-4,...,4), Gamma = diag((-1)^j).
The initial even-site mode is (1,0,-1,0,1,0,-1,0,1)/sqrt(5).
"""

from bisect import bisect_left
from fractions import Fraction as F
from functools import cache
from math import factorial, inf, nextafter


B = 1536
LIMIT = B//8
DEGREE = 70
Q = (1, 0, -1, 0, 1, 0, -1, 0, 1)
DEN = 5*(factorial(DEGREE)*B**DEGREE)**2
NODE_ERROR = F(1, 10**22)
SECOND = 4*7**2*4  # Two Duhamel derivatives of the mean.
SLACK = F(SECOND, 8*B**2) + NODE_ERROR


def _numerator(s):
    """Integer numerator for the position mean at m=s/B before Taylor error."""
    diag = tuple(256*(j-4) + (-1)**j*s for j in range(9))
    real, imag, term = list(Q), [0]*9, Q
    for k in range(1, DEGREE+1):
        padded = (0, *term, 0)
        term = [7*(diag[j]*a - 768*(padded[j]+padded[j+2])) for j, a in enumerate(term)]
        real = [B*k*a for a in real]
        imag = [B*k*a for a in imag]
        out = imag if k % 2 else real
        sign = (-1)**((k+1)//2)
        for j, a in enumerate(term):
            out[j] += sign*a
    return sum((j-4)*(real[j]**2+imag[j]**2) for j in range(9))


@cache
def _table():
    """Increasing negative drift through the signed grid, with rigorous slope checks."""
    tail = F(301, 24)**(DEGREE+1)/factorial(DEGREE+1)
    if 4*(2+tail)*tail >= NODE_ERROR:
        raise ArithmeticError("Taylor remainder too large")
    positive = tuple(-_numerator(s) for s in range(LIMIT+1))
    steps = [(a-b)*B for a, b in zip(positive, positive[1:])]
    low, high = F(min(steps), DEN), F(max(steps), DEN)
    radius = F(SECOND, 2*B) + 2*B*NODE_ERROR
    if positive[0] or low-radius <= -F(84, 10) or high+radius >= -F(65, 10):
        raise ArithmeticError("No certified monotone inverse")
    # Reflection reverses F and X. Staggering and conjugation reverse both m and F.
    nodes = tuple(-a for a in positive[:0:-1]) + positive
    return nodes, low, high


def certificate():
    nodes, low, high = _table()
    endpoint = float(F(nodes[-1], DEN))
    return dict(records=21, domain=[-.125, .125], spacing=1/B, taylor_degree=DEGREE,
                node_error=float(NODE_ERROR), secants=[float(low), float(high)],
                derivative=[-8.4, -6.5], interpolation_error=float(SLACK)+1e-15,
                range=[-endpoint, endpoint])


def _finite(x):
    try:
        return F(x)
    except (ValueError, TypeError, OverflowError) as exc:
        raise ValueError("Expected a finite real number") from exc


def response(mass):
    """Piecewise linear prediction with the error reported by certificate()."""
    x = _finite(mass)*B+LIMIT
    if not 0 <= x <= 2*LIMIT:
        raise ValueError("Outside calibrated range")
    nodes = _table()[0]
    j = min(int(x), 2*LIMIT-1)
    return float(-(nodes[j] + (x-j)*(nodes[j+1]-nodes[j]))/DEN)


def invert(mean, error):
    """Enclose all compatible m in [-1/8,1/8] for a mean with absolute error."""
    observed, err = -_finite(mean), _finite(error)
    if err < 0:
        raise ValueError("Negative mean error")
    nodes = _table()[0]
    left = max(nodes[0], (observed-err-SLACK)*DEN)
    right = min(nodes[-1], (observed+err+SLACK)*DEN)
    if left > right:
        raise ValueError("Incompatible with calibrated range")

    def crossing(value):
        i = max(1, bisect_left(nodes, value))
        frac = F(value-nodes[i-1], nodes[i]-nodes[i-1])
        return float((i-1-LIMIT+frac)/B)

    return max(-.125, nextafter(crossing(left), -inf)), min(.125, nextafter(crossing(right), inf))
