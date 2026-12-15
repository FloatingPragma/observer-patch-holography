"""Reconstruct the specified two-level price from arrivals under its trace assumption."""

from math import acos, asin, atan2, log, pi, sqrt

import numpy as np
from scipy.linalg import eigh, expm

from ...dynamics import Sector
from ..chart_links import graph
from . import four, tip

STOPS = (4, 16, 64, 256, 1024, 4096, 16384)
DELAYS = (0, 1, 2, *(u+j for u in STOPS for j in (-1, 0, 1)))
BIASES = (-3, 0, 3)


def route(f, outer=0):
    """The first outer cut points from holder 1 toward 0 for the waiting lower."""
    s = Sector(four.EDGES, {0: 0, 1: 5, 2: 0, 3: 0}, (-f, outer, 0))
    seats = [next(j for j, w in enumerate(s.words) if w[k] == 5) for k in (1, 0, 2, 3)]
    prices = np.array(s.electric)[seats]
    current = s._generator((1,))[np.ix_(seats, seats)]
    return prices, current


def arrivals(f, times=DELAYS, *, offset=0.):
    """Wait at the first holder. Read only the arrivals after one bare middle pulse."""
    prices, current = route(f)
    h = four.side(False, False)+np.kron(np.diag(prices[:2]+offset), graph.I)
    e, u = eigh(h)
    y = (np.exp(-1j*np.outer(times, e))*(u.conj().T @ tip.launch())) @ u.T
    z = np.zeros((len(times), 4, graph.N), complex)
    z[:, :2, :] = y.reshape(-1, 2, graph.N)
    v = np.einsum("ab,tbk->tak", expm(-1j*current), z)
    return np.sum(abs(v[:, 2])**2, axis=1)


def frequency(data, error):
    """One early curvature and a sequence of direction disks disambiguate the fringes."""
    if len(data) != len(DELAYS):
        raise ValueError("Incomplete arrival record")
    a, b, d = data[:3]
    if min(a-b, a-d) <= 2*error:
        raise ValueError("No resolved loss of arrival")
    c0 = (a-d-2*error)/(2*(a-b+2*error))-1
    c1 = (a-d+2*error)/(2*(a-b-2*error))-1
    if not -1 < c0 <= c1 < 1:
        raise ValueError("The initial oscillation is unresolved")
    lo, hi = acos(c1)/2, acos(c0)/2
    factors = [sqrt((1-c)/(1+c)) for c in (c0, c1)]
    for t, (a, b, d) in zip(STOPS, np.reshape(data[3:], (-1, 3)), strict=True):
        x = 2*b-a-d
        y = [(a-d+k)*f for k in (-2*error, 2*error) for f in factors]
        centre = (max(y)+min(y))/2
        radius = np.hypot(4*error, (max(y)-min(y))/2)
        norm = np.hypot(x, centre)
        if radius >= norm:
            raise ValueError("No angular information in the neighbouring delays")
        angle = atan2(centre, x)
        width = asin(radius/norm)
        possible = []
        for j in range(t//2+2):
            x0 = max(lo, (angle+2*pi*j-width)/(2*t))
            x1 = min(hi, (angle+2*pi*j+width)/(2*t))
            if x0 <= x1:
                possible.append((x0, x1))
        if len(possible) != 1:
            raise ValueError("Missing or ambiguous winding")
        lo, hi = possible[0]
    return lo, hi


def solve(negative, positive, triple):
    """Interpolate squared frequencies at the three ratios of integer field differences."""
    (a, b), (c, d), (e, f) = negative, positive, triple
    # w = (triple^2 + negative^2 - 2 positive^2)/8. Use correlated endpoints.
    w = ((e*e+a*a-2*d*d)/8, (f*f+b*b-2*c*c)/8)
    u = ((3*a*a+6*c*c-f*f)/8, (3*b*b+6*d*d-e*e)/8)
    v = ((c*c-b*b)/2, (d*d-a*a)/2)
    if min(w[0], u[0], v[0]) <= 0:
        raise ValueError("The signed prices are unresolved")
    g = tuple(map(sqrt, u))
    field = tuple(2*sqrt(x) for x in w)
    turn = (v[0]/(g[1]*field[1]), v[1]/(g[0]*field[0]))
    rest = (g[0]+field[0]/2-d, g[1]+field[1]/2-c)
    return dict(rate=g, field=field, turn=turn, rest=rest)


def sample(trials=4_000_000, seed=797, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    error = sqrt(log(2*len(BIASES)*len(DELAYS)/risk)/(2*trials))+1e-8
    rows = []
    for f in BIASES:
        p = arrivals(f)
        k = rng.binomial(trials, p)
        rows.append(dict(field=f, rates=p.tolist(), hits=k.tolist(),
                         frequency=frequency(k/trials, error)))
    return dict(trials=trials, seed=seed, risk=risk, error=error, times=DELAYS, rows=rows,
                fit=solve(*(r["frequency"] for r in rows)))
