"""A rational local filter with an interval certificate. No chart or launches as inputs."""

from math import isqrt

import sympy as sp


def envelope(n, gap):
    """Return Q(z) in ascending powers and a bound on 2 sqrt(1-z) Q(z)^2 - 1.

    The domain is 0 <= z <= 1-gap^2. The integer n counts interpolation nodes.
    Q(H^2) costs at most 2(n-1) local exchanges. See ENVELOPE.md.
    """
    if not isinstance(n, int) or n < 1 or not 0 < gap < 1 or isinstance(gap, float):
        raise ValueError("Expected a positive node count and an exact gap in (0, 1)")
    b = 1-sp.Rational(gap)**2
    z = sp.Symbol("z")
    target = sp.Poly(sp.chebyshevt(n, 2*z/b-1), z, domain=sp.QQ)
    norm = 1/target.LC()
    best = 1/target.eval(1)
    bits = 8
    while True:
        # Move the nodes so the desired fourth roots are themselves rational.
        # The resulting interpolation is exact. Bound the change in the monic product.
        unit = 1 << bits
        nodes = {}
        for (lo, _), _count in target.intervals(eps=sp.Rational(1, unit)):
            v = sp.Rational(isqrt(isqrt(int(unit**4/(4*(1-lo))))), unit)
            nodes[1-1/(4*v**4)] = v
        bits *= 2
        if len(nodes) < n or min(nodes) <= 0 or max(nodes) >= b:
            continue
        poly = sp.Poly.from_list([1], z, domain=sp.QQ)
        for x in nodes:
            poly *= sp.Poly(z-x, z)
        err = sum(abs(c)*b**k for (k,), c in (poly-target.monic()).terms())
        rho = (norm+err)/poly.eval(1)
        if rho < 1 and 100*rho <= 101*best:
            break

    # Lagrange interpolation, then round every coefficient up to a common dyadic grid.
    slope = poly.diff()
    interpolant = sp.Poly(0, z, domain=sp.QQ)
    for x, v in nodes.items():
        basis = poly.exquo(sp.Poly(z-x, z))
        interpolant += basis.mul_ground(v/slope.eval(x))
    unit = 1
    while unit*rho < 16*n:
        unit *= 2
    coeff = tuple(sp.ceiling(unit*interpolant.nth(k)/(1-rho))/unit for k in range(n))
    cap = ((1+rho)/(1-rho)+sp.Rational(3*n, 2*unit))**2-1
    return coeff, cap


def mix(values, incoming, outgoing):
    """Apply (U + U^T)/2 given the two locally compared means per ring."""
    return {(i, j): incoming[i]+outgoing[j]-values[j, i] for i, j in values}


def apply(coefficients, initial):
    """Calculation on the directed graph. No settlement or extra receipts claimed."""
    from collections import defaultdict

    def step(v):
        inward, outward, sizes = defaultdict(int), defaultdict(int), defaultdict(int)
        for (i, j), x in v.items():
            inward[j] += x
            outward[i] += x
            sizes[i] += 1
        return mix(v, {i: x/sizes[i] for i, x in inward.items()},
                   {i: x/sizes[i] for i, x in outward.items()})

    out = {k: coefficients[-1]*v for k, v in initial.items()}
    for c in reversed(coefficients[:-1]):
        out = {k: x+c*initial[k] for k, x in step(step(out)).items()}
    return out
