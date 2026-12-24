"""Can a single angular oscillator supply the measured incoming increments?"""
import json
from math import ceil, pi, sin, sqrt

import numpy as np
from scipy.linalg import toeplitz
from scipy.stats import norm

from . import boundary, charged_flight as cf, inboxes, null_current as nc


RATIO = 64/181  # (49/8 - 117/40)/(49/8 + 117/40)


def plane(k, length):
    """Factors of the real skew commutator per unit public epsilon."""
    if not (0 < k < 6 and length >= 2):
        raise ValueError("need a stable mode and two readings")
    theta = 2*np.arcsin(k/6)
    t = theta*np.arange(length)
    return sqrt(2*k**4/(9*sin(theta)))*np.column_stack([np.cos(t), np.sin(t)])


def cost(basis, covariance):
    """One positive singular value of the whitened commutator."""
    q = np.linalg.solve(np.linalg.cholesky(covariance), basis)
    return float(sqrt(np.linalg.det(q.T @ q)))


def split(basis, covariance):
    """Construct independent opposite commutators at the sharp action limit."""
    c = np.linalg.cholesky(covariance)
    orth, _ = np.linalg.qr(np.linalg.solve(c, basis))
    oscillator = .5*(c @ orth) @ (c @ orth).T
    return oscillator, covariance-oscillator


def correlated(basis, covariance, theta, rate):
    """Necessary and sufficient bounds (separately) allowing correlated noise."""
    q = np.linalg.solve(np.linalg.cholesky(covariance), basis)
    top = float(np.linalg.eigvalsh(q.T @ q)[-1])
    inverse = np.tanh(pi*theta/rate) if rate else 1.
    squeezed = np.tanh(pi*theta/(2*rate)) if rate else 1.
    return dict(necessary=float(.5*top*inverse), sufficient=float(top*squeezed))


def delivery_test(key, d, pin):
    """One quadrupole. Use the same round chart as the two-inbox comparison."""
    n = len(d["j"])
    basis = plane(d["k"][3], n)
    g = cost(basis, np.eye(n))
    theta = 2*np.arcsin(d["k"][3]/6)
    limit = inboxes.evidence(key, pin)["max_HP"]["centres"]
    scales = {}
    for rate in [0., boundary.CURVATURE["hand"], 200.]:
        c = toeplitz(nc.correlations(rate, n, order=128))
        scales[str(rate)] = correlated(basis, c, theta, rate)
    return dict(length=n, norm=g, delivery_limit=limit,
                independent_minimum=g/(9.05+.7*limit),
                correlated_minimum=g/(2*(1+limit/(pi*theta))*(9.05+.7*limit)),
                checks=scales)


def capped(weights, radius):
    """Support of a nonnegative vector on a Euclidean ball with entry cap one."""
    if radius < 0 or np.any(weights < 0):
        raise ValueError("invalid transfer weights")
    w = np.sort(weights)[::-1]
    total = 0.
    for i, current in enumerate(w):
        length = np.linalg.norm(w[i:])
        if radius*current <= length:
            return float(total+radius*length)
        total += current
        radius = sqrt(radius**2-1)
    return float(total)


def attenuation(data, ratio, max_rate):
    """Let every write and harmonic choose a different attenuation."""
    information = response = spread = limited = free = 0.
    ceiling = 9.05+.7*max_rate
    for d in data.values():
        k = d["k"]
        theta = 2*np.arcsin(k/6)
        thermal = 1+max_rate/(pi*theta)
        radius = np.sqrt(4*ratio*thermal*ceiling/(2*k**4/(9*np.sin(theta))))
        variance = 6+d["alpha"]*k**2/3
        w = d["j"]/variance
        weights = w*d["j"]
        response += np.sum(w*(d["close"]-d["opening"]+d["loop"]))
        information += weights.sum()
        spread += np.sum(w*w)*ratio*ceiling/6
        for col, cap in zip(weights.T, radius, strict=True):
            limited += capped(col, cap)
            free += cap*np.linalg.norm(col)
    sd = sqrt(information+spread)/information
    gain = response/information

    def bound(total):
        upper = total/information
        return dict(upper=float(upper), tail=float(norm.sf((gain-upper)/sd))
                    if gain > upper else 1.)

    return dict(observed=float(gain), sd=float(sd), attenuated=bound(limited),
                uncapped=bound(free))


def report():
    pins = cf.bookings()
    data = {key:boundary.read(key, pin) for key, pin in pins.items()}
    blocks = {key:nc.blocks(key, d) for key, d in data.items()}
    rates = {name:boundary.CURVATURE[name] for name in ("flat", "hand")}
    rows = {}
    for name, rate in dict(**rates, white=None).items():
        costs = {}
        scores = []
        for key, d in data.items():
            n = len(d["j"])
            cov = toeplitz(nc.correlations(rate, n)) if rate is not None else np.eye(n)
            costs[key] = [cost(plane(float(k), n), cov) for k in d["k"][[0, 3]]]
            scores.extend(nc.diagonal(block, cov) for block in blocks[key])
        limit = nc.score(scores)["upper"]
        if limit is None:
            raise ArithmeticError("even zero fluctuation fails")
        threshold = max(map(max, costs.values()))
        if name == "white":
            threshold *= RATIO
        eps = limit/threshold
        rows[name] = dict(by_history=costs, minimum_ratio=threshold, noise_upper=limit,
                          epsilon_upper=eps, unit_gain_minimum_power=ceil(1/(6*eps)))
    key = "L2-6093"
    test = delivery_test(key, data[key], pins[key])
    scales = dict(bulk=1/(16*pi*pi), radial=1/(4*pi))
    measurements = {name:attenuation(data, r, .000116) for name, r in scales.items()}
    return dict(results=rows, delivery=test, scales=scales, transfer=measurements)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
