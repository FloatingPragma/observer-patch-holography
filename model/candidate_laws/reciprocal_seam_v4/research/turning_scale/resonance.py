"""Exact signed gap intersections and a finite-precision counterexample."""

from math import hypot, pi, sin

import numpy as np
import sympy as sp

from . import frame


def path(n):
    if n < 2:
        raise ValueError("A battery needs a contact")
    a = sp.zeros(n)
    for i in range(n-1):
        a[i:i+2, i:i+2] += sp.Matrix([[1, -1], [-1, 1]])
    return a


def common(laplacian, order, count=1):
    """Polynomial with one simple root per possible signed payment per excitation."""
    if (laplacian != laplacian.T or any(x.is_Integer is not True for x in laplacian)
            or order < 1 or count not in (1, 2)):
        raise ValueError("Expected integer battery, finite order and one or two excitations")
    x = sp.Symbol("x")
    eye = sp.eye(laplacian.rows)
    diff = sp.kronecker_product(laplacian, eye)-sp.kronecker_product(eye, laplacian)
    gaps = sp.Poly(diff.charpoly(x).as_expr().subs(x, count*x), x, domain=sp.QQ)
    turns = sp.Poly(sp.chebyshevt(order, x)-1, x, domain=sp.QQ)
    return gaps.gcd(turns).sqf_part().monic().as_expr().factor()


def almost(n=752, k=173):
    """A path whose neutral tag can imitate payment of half a contact unit."""
    if not 0 < k < n:
        raise ValueError("Unknown excited path mode")
    a = np.cos(pi*k*(np.arange(n)+.5)/n)*np.sqrt(2/n)
    # Read adjacent differences independently of the closed-form mode value.
    paid = float(np.diff(a) @ np.diff(a))
    mismatch = frame.G*(.5-paid)
    rate = 2*frame.G
    w = hypot(rate, mismatch/2)
    sent = (rate*sin(2*w)/w)**2
    return dict(paid=paid, missed=1-sent, switch=sent*mismatch)
