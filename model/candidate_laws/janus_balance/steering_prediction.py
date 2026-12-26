"""Reconstruct the missing pair table from the axial probes and conditional extremality."""

from functools import cache
from math import log, sqrt

from .exact import ROOT
from .menu import dot


G = ROOT/5
PORTS = (0, 1, 7, 10, 11, 5)


@cache
def axial(port):
    """Mean and correlation with the axial answer, using just the two ring moves."""
    plus = (1+G)*dot(port, 5)/2
    minus = (1-G)*dot(port, 7)/2
    return plus+minus, plus-minus


@cache
def expansion(port):
    """Decompose a direction on 0,5,7 using only the measured native Gram table."""
    a, b, c = (dot(port, p) for p in (0, 5, 7))
    total = (b+c-2*G*a)/(1+dot(5, 7)-2*G*G)
    delta = (b-c)/(1-dot(5, 7))
    return a-G*total, (total+delta)/2, (total-delta)/2


@cache
def product_mean(a, b):
    mean, z = axial(a)
    # A negative reply on 5 or 7 determines the sign on 0 at the partner.
    left = mean+(1-axial(5)[0])*dot(a, 0)
    right = mean-(1-axial(7)[0])*dot(a, 0)
    x, y, w = expansion(b)
    return x*z+y*left+w*right


def conditional(a, b, sign):
    return (axial(a)[0]+sign*product_mean(a, b))/(1+sign*axial(b)[0])


def intervals(row):
    """Concurrent bounds on the five probabilities of the registered test."""
    pair, *directions = row["pairs"]
    n = sum(pair)
    radius = sqrt(log(480)/(2*n))
    upper_zero = 1-480**(-1/n)
    local = pair[0]/n+radius
    lower = []
    g = 1/sqrt(5)
    for both, _, leak, _ in directions:
        r = (both+leak)/n
        l = leak/n+radius if leak else upper_zero
        local += l
        lower.append((1+g)*(r-radius)/2-g*l-2*g*sqrt(l*(r+radius)))
    return local, tuple(lower)
