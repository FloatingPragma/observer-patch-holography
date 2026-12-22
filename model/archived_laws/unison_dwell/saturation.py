"""Exact finite inequalities in SATURATION.md. No sampled histories."""
from collections import Counter
from fractions import Fraction as Q
from math import comb, factorial

import sympy as sp


def prediction():
    """Return the numerator and denominator of the fifth rate variance
    before adding imprecision, as polynomials in (lambda, d).
    """
    frequency, share = sp.symbols("lambda d")

    def poly(value):
        return sp.Poly(value, frequency, share, domain=sp.QQ)

    k = poly(frequency)
    f = poly(share / 3)
    g = k * f
    a, recoil = sp.Rational(3, 2), sp.Rational(1, 6)
    x = c = p = det = poly(0)
    den = poly(1)
    for j in range(5):
        # Closing and next opening recoil, then prediction.
        p, det = p + k * den * recoil, det + k * x * recoil
        if j == 4:
            break
        # Condition on one rate. All covariance entries and the determinant
        # have the common denominator den, including after conditioning.
        x, c, p, det, den = a*x + det, a*c, a*p, a*det, a*den + p
        # Drift with its position recoil, then two deterministic half kicks.
        x, c, det = x + 2*f*c + f*f*p + den*recoil, c + f*p, det + p*recoil
        p, c = p - 2*g*c + g*g*x, c - g*x
    return p, den


def bernstein_bounds():
    """Minimum coefficient per rectangle after division by lambda."""
    p, den = prediction()
    k = sp.Poly(p.gens[0], *p.gens, domain=sp.QQ)
    b = (p - sp.Rational(2, 5)*k*den).exquo(k)
    m, n = b.degree_list()
    coeff = sp.Matrix(m+1, n+1, b.nth)

    def basis(degree, left, width):
        # Substitute left + width*u, then convert powers of u to Bernstein.
        change = sp.Matrix(degree+1, degree+1, lambda i, j:
                           comb(j, i)*left**(j-i)*width**i if j >= i else 0)
        power = sp.Matrix(degree+1, degree+1, lambda i, j:
                          sp.Rational(comb(i, j), comb(degree, j)))
        return power * change

    h, w = sp.Rational(25, 2), sp.Rational(1, 4)
    return tuple(min(basis(m, i*h, h) * coeff * basis(n, j*w, w).T)
                 for i in (0, 1) for j in (2, 3))


def busy_bound():
    """Upper bound on limiting inverse diagonal and lower Gaussian tail."""
    # pi > 3.141, sqrt(3) < 1.733, 1/sqrt(5) > .447.
    pi_min, rho, c = Q(3141, 1000), Q(1733, 1000), Q(447, 1000)
    ell2 = Q(121, 100)
    assert rho**2 > 3 and 5*c*c < 1
    assert 5*rho/(4*pi_min) * 6*(1-c)/(1+2*c) < ell2
    # Neumann series on the regular triangular lattice.
    b = Q(3, 2) + Q(12, 5)/ell2
    r = Q(2, 5) / (ell2*b)
    steps = [(1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1)]
    counts = Counter({(0, 0): 1})
    series = Q(0)
    for j in range(10):
        series += counts[0, 0] * r**j
        nxt = Counter()
        for (x, y), number in counts.items():
            for dx, dy in steps:
                nxt[x+dx, y+dy] += number
        counts = nxt
    inv = (series + (6*r)**10/(1-6*r))/b
    # Round the argument up strictly to absorb the local-limit error.
    z, scale = Q(968, 1000), Q(1129, 1000)
    assert 3*inv < z*z and scale**2*pi_min > 4
    erf_upper = scale * sum((-1)**k*z**(2*k+1)/((2*k+1)*factorial(k))
                            for k in range(7))
    return inv, 1-erf_upper


def renewal_bounds(p=Q(17, 100)):
    """Upper bound on mean search cost, lower bounds on reward and speed."""
    q = 1-p
    cost = 1 + q**7 + q**26/(1-q**19)
    weight, reward = Q(1), Q(0)
    for j in range(1, 4):
        size = 1 + 3*j*(j+1)
        reward += weight * sum(1-(1-p**r)**size for r in range(1, 6))
        weight *= q**size
    return cost, reward, (reward-cost)/(reward+cost)


if __name__ == "__main__":
    print("Bernstein minima", bernstein_bounds())
    print("Inverse diagonal, busy probability", *map(float, busy_bound()))
    print("Search cost, reward, speed", *map(float, renewal_bounds()))
