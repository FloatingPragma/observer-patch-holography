"""Infer a return length from electric records on two controlled boundaries."""

from math import asinh, atanh, ceil, cosh, exp, floor, pi, sin, sinh, sqrt, tanh

import numpy as np

ERROR = 1e-10
RATES = (.25, .5, .5, .5)
INDICES = ((0, 0), (1, 0), (1, 1), (1, -1))
PAD = 1e-11


def waves(n, index):
    x, y = (j*pi/2 for j in index)
    return sum(4*sin(w/(2*n))**2 for w in (x, y, x-y))


def impulses(n, distance):
    """Advance the actual face and link writes. Read only the two inward links."""
    if distance < 3 or n < 1:
        raise ValueError("Keep the two inward links distinct and the clock positive")
    g = np.array([waves(n, k) for k in INDICES])[:, None]
    field = np.zeros((len(g), distance+1))
    electric = np.zeros((len(g), distance))
    horizontal = np.zeros((len(g), distance-1))
    rows = np.zeros((2, len(g), 160*n+1))
    for t in range(160*n+1):
        field[:, [0, -1]] = float(t == 0)
        before = electric[:, [0, -1]]
        electric += field[:, :-1]-field[:, 1:]
        change = electric[:, [0, -1]]-before
        rows[0, :, t] = field[:, 0]-change[:, 0]
        rows[1, :, t] = field[:, -1]+change[:, 1]
        horizontal += g*field[:, 1:-1]
        field[:, 1:-1] -= (horizontal+electric[:, 1:]-electric[:, :-1])/12
    return np.round(rows, 10)


def filtered(series, n, rate):
    """Bound the infinite transform using |h_t| ≤ t for the driven chain."""
    z = exp(-rate/n)
    count = len(series)
    radius = ERROR/(1-z)+z**count*(count/(1-z)+z/(1-z)**2)+PAD
    value = float(series @ (z**np.arange(count)))
    return value-radius, value+radius


def angles(n, rate, index, gain):
    if not 0 < gain[0] <= gain[1]:
        raise ValueError("Unresolved field gain")
    g = waves(n, index)
    v = 4*sinh(rate/(2*n))**2
    return tuple(2*asinh(sqrt(g+v/a)/2) for a in gain[::-1])


def infer(n, uniform):
    gain = (uniform[1]-ERROR, uniform[1]+ERROR)
    angles0 = angles(n, RATES[0], INDICES[0], gain)
    bounds = filtered(uniform, n, RATES[0])
    lengths = []
    for eta, h in zip(angles0, bounds, strict=True):
        x = (cosh(eta)-h)/sinh(eta)
        if not 0 < x < 1:
            raise ValueError("Finite return unresolved")
        lengths.append(2*atanh(x)/eta)
    low, high = lengths[1]-PAD, lengths[0]+PAD
    distance = ceil(low)
    if distance < 3 or distance != floor(high):
        raise ValueError("No unique integer thickness")
    return gain, distance, (low/n, high/n)


def limit(n, distance, index, rate, gain):
    """Continuum flux per boundary amplitude, with an explicit lattice allowance."""
    x, y = (j*pi/2 for j in index)
    w = distance/n
    low, high = [sqrt(x*x+y*y+(x-y)**2+rate**2/a) for a in gain[::-1]]
    c = (x**4+y**4+(x-y)**4+rate**4*cosh(rate/n)/gain[0])/12
    u = sqrt(high**2+c/n**2)
    d = c/(low*n**2)
    error = d+u**3/(8*n**2)+high*w/2*(d+u**3/(24*n**2))
    return low*tanh(w*low/2), high*tanh(w*high/2), error


def analyse(n, rows):
    """Use only the first preparation to recover the gain and the unknown length."""
    gain, distance, interval = infer(n, rows[0])
    tests = []
    for series, index, rate in zip(rows[1:], INDICES[1:], RATES[1:], strict=True):
        low, high = angles(n, rate, index, gain)
        lo, hi = filtered(series, n, rate)

        def transfer(angle):
            return cosh((distance/2-1)*angle)/cosh(distance*angle/2)

        forecast = (transfer(high)-PAD, transfer(low)+PAD)
        gap = lo-exp(-low)
        if lo > forecast[1] or hi < forecast[0] or gap <= PAD:
            raise ValueError("Failed the depth prediction or tied with infinite depth")
        flux = (n*(cosh(low)-hi), n*(cosh(high)-lo))
        left, right, allowance = limit(n, distance, index, rate, gain)
        delta = max(0., flux[0]-right, left-flux[1])
        if delta > allowance+PAD:
            raise ValueError("Normal response outside the continuum estimate")
        tests.append(dict(gap=gap, residual=delta, bound=allowance,
                          measured=(lo, hi), prediction=forecast, flux=flux))
    return interval, distance, tests


def run():
    for n in (16, 32, 64):
        for d in (n//2, n, 3*n//2):
            trials = [analyse(n, row) for row in impulses(n, d)]
            if any(length != d for _, length, _ in trials):
                raise ValueError("Wrong length at an endpoint")
            yield n, d, trials


if __name__ == "__main__":
    for width, cells, results in run():
        print(width, cells, results[0][0], [(row["gap"], row["residual"], row["bound"])
                                            for row in results[0][2]])
