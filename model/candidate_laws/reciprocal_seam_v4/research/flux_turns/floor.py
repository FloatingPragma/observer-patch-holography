"""Sharp work floor above the cheapest parking of a single charge on a tree."""

from math import asin, sqrt
from operator import index

import numpy as np
from scipy.linalg import expm
from scipy.special import betaincinv

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...dynamics import PHASE_DENOMINATOR, RATE, WORK_PER_PHASE
from ..internal_charge.balance import clock
from .turns import Release


def step(stock):
    # All allowed odd charges have odd changes of square after division by |q|.
    if stock not in (1, 2, 3, 4, 5):
        raise ValueError("One single among vacancies is required")
    return abs(CHARGE_THIRDS[stock])/PHASE_DENOMINATOR


def lower(stock, degree=3, g=RATE):
    d = step(stock)
    if not 1 <= index(degree) <= 3 or g <= 0:
        raise ValueError("Require one to three contacts and a positive exchange rate")
    trace = (degree+1)*g+d
    return 2*g*d/(trace+sqrt(trace*trace-4*g*d))


def star(stock, degree):
    """Choose the smallest downward change of square on every outgoing edge."""
    lower(stock, degree)
    q = CHARGE_THIRDS[stock]
    f = (q + (1 if q > 0 else -1 if q < 0 else 0))//2
    edges = [(0, j+1) for j in range(degree)]
    labels = dict.fromkeys(range(degree+1), 0)
    labels[0] = stock
    return Release(edges, labels, [f]*degree)


def witness(stock, degree=3, repeats=24):
    """Prepare at the hub. No eigenvector or target enters the filter."""
    s = star(stock, degree)
    park = float(min(s.electric))
    h = s.hamiltonian-park*np.eye(len(s.words))
    cap = 2*degree*RATE+step(stock)
    x = np.linalg.matrix_power(np.eye(len(s.words))-h/cap, repeats) @ s.launch()
    accepted = float(np.vdot(x, x).real)
    x /= sqrt(accepted)
    mean = float(np.vdot(x, h @ x).real)
    prepared = float(h[0, 0])
    refused = (prepared-accepted*mean)/(1-accepted) if accepted < 1 else None
    flags = [float(abs(x[0])**2)]
    flags += [float(np.linalg.norm(x-s.exchange(i) @ x)**2/4) for i in range(degree)]
    price = step(stock)*flags[0]+2*RATE*sum(flags[1:])
    if abs(mean-price) > 1e-11:
        raise ValueError("The hub flags lost part of the price")
    return dict(stock=stock, degree=degree, park=park, price=price, accepted=accepted,
                rejected=refused, prepared=prepared, width=float(np.linalg.norm(h @ x-mean*x)),
                flags=flags, lower=lower(stock, degree))


def binomial(k, n, tail):
    """Two one-sided binomial inversions for a possibly rare output."""
    lo = 0. if k == 0 else betaincinv(k, n-k+1, tail)
    hi = 1. if k == n else betaincinv(k+1, n-k, 1-tail)
    return max(0., lo-1e-10), min(1., hi+1e-10)


def sample(trials=10_000_000, seed=631, risk=.01):
    """Read the high-field position and three difference ports on separate banks."""
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    tail = risk/30
    rows = []
    for stock in (5, 1, 4):
        row = witness(stock)
        k = rng.binomial(trials, [*row["flags"], clock()[1][1]])
        interval = []
        for p in np.array([binomial(z, trials, tail) for z in k]).T:
            g = asin(sqrt(p[-1]))
            interval.append(float(step(stock)*p[0]+2*g*p[1:4].sum()))
        rows.append(dict(**row, hits=k.tolist(), interval=interval))
    return dict(trials=trials, seed=seed, risk=risk, tail=tail, rows=rows)


def sweep(s):
    """Charge each layer from its own incoming comparison signs."""
    x = s.launch()
    park = float(min(s.electric))
    costs, arrivals = [], []
    for active in s.layers:
        price = s.work(x, active)["total"]/WORK_PER_PHASE-park
        x = expm(-1j*s._generator(active)) @ x
        after = s.work(x, active)["total"]/WORK_PER_PHASE-park
        if abs(after-price) > 1e-11:
            raise ValueError("A live comparison lost work")
        costs.append(price)
        arrivals.append(float(1-abs(x[0])**2))
    return dict(costs=costs, arrivals=arrivals, average=sum(costs)/len(costs))


def wait(length):
    """Give the only contact incident to the launch the last priority."""
    edges = [(j, j+1) for j in range(index(length))]
    labels = dict.fromkeys(range(length+1), 0)
    labels[length] = 5
    return sweep(Release(edges, labels, [0]*length))
