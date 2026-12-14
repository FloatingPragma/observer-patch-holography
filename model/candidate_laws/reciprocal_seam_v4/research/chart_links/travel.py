"""Motion on a periodic row of receivers. A port reading chooses the sense of one step."""

from math import asin, atan2, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE
from ..charged_words.words import group
from ..flux_turns import turns
from . import graph, source

TIMES = (1, 4, 16, 64, 256)
SIZE = 6
WAIT = 2


def directions():
    """The oriented invariant axis of the booked spatial turn in each chart."""
    w = group()
    a = w.charts[graph.primitive()][:3, :3].real
    axis = np.array([a[2, 1]-a[1, 2], a[0, 2]-a[2, 0], a[1, 0]-a[0, 1]])
    axis /= np.linalg.norm(axis)
    return np.array([w.charts[r][:3, :3].real @ axis for r in graph.section()[0]])


def signs():
    a = directions()
    return np.sign(a @ a[0])


def release(p, g=RATE):
    m = graph.price()*(g/RATE)
    d = g*np.diag(1-np.exp(-1j*p*signs()))
    return np.block([[m, d], [d.conj().T, -m]])


def direct(p):
    """Control that simply advances the receiver on the five-cycle itself."""
    t, b = graph.contacts()
    move = t*np.exp(-1j*p*signs())
    return RATE*(3*graph.I-move-move.conj().T-b)


def curvature():
    """Second-order response of the positive pair through all sixty opposite columns."""
    m = graph.price()
    e, u = np.linalg.eigh(m)
    y = signs()[:, None]*u[:, :2]
    c = RATE**2*y.conj().T @ np.linalg.solve(m+e[0]*graph.I, y)
    h = .001
    low = np.linalg.eigvalsh(release(h))[graph.N:graph.N+2]
    other = np.linalg.eigvalsh(release(-h))[graph.N:graph.N+2]
    return dict(inverse=(1/(2*np.linalg.eigvalsh(c))).tolist(),
                finite=(h*h/(low+other-2*e[0])).tolist(),
                direct=np.linalg.eigvalsh(direct(.1))[:2].tolist())


def rates(x):
    """The alternating pattern, with two distinct coherent recombinations."""
    e, u = np.linalg.eigh(release(pi))
    v = u.conj().T @ np.r_[x, 0*x]
    data = []
    for t in TIMES:
        a, b = np.split(u @ (np.exp(-1j*e*t)*v), 2)
        data.append([float(np.linalg.norm(b)**2), float(np.linalg.norm(a+b)**2/2),
                     float(np.linalg.norm(a+1j*b)**2/2)])
    return data


def fit(data, error):
    """Recover the diagonal and transfer from occupation, contrast and elapsed counts."""
    z, a, _ = data[0]
    if min(z, a-.5) <= error:
        raise ValueError("The ratio of the two terms is unresolved")
    lo = (a-.5-error)/(z+error)
    hi = (a-.5+error)/(z-error)
    f0, f1 = sqrt(1+lo*lo), sqrt(1+hi*hi)
    left, right = 0., pi
    for t, (z, _, y) in zip(TIMES, data, strict=True):
        x0, x1 = 1-2*(z+error)*f1**2, 1-2*max(0., z-error)*f0**2
        ends = [(2*(y+d)-1)*f for f in (f0, f1) for d in (-error, error)]
        y0, y1 = min(ends), max(ends)
        length = np.hypot(x1+x0, y1+y0)
        radius = np.hypot(x1-x0, y1-y0)
        if length <= radius:
            raise ValueError("The oscillation is unresolved")
        angle = atan2(y1+y0, x1+x0)
        width = asin(radius/length)
        allowed = []
        for j in range(t+1):
            lower = max(left, (angle+2*pi*j-width)/(2*t))
            upper = min(right, (angle+2*pi*j+width)/(2*t))
            if lower <= upper:
                allowed.append((lower, upper))
        if len(allowed) != 1:
            raise ValueError("Ambiguous clock or inconsistent motion")
        left, right = allowed[0]
    return dict(energy=(left, right), rest=(left*lo/f0, right*hi/f1),
                gain=(left/(2*f1), right/(2*f0)))


def forecast(gain, hand):
    """The opposite sense of the held impulse and the third half-turn flag."""
    x, _ = source.prepare()
    g = sum(gain)/2
    p = hand*2*pi/SIZE
    z = expm(-1j*WAIT*release(p, g)) @ np.r_[x, 0*x]
    y = z[graph.N:]
    l = graph.generator(turns.axes()[2], left=True)
    margin = 8*WAIT*(gain[1]-gain[0])/2+1e-8

    def bounds(a):
        return max(0., a-margin), min(1., a+margin)

    return dict(transfer=bounds(float(np.linalg.norm(y)**2)),
                joint=bounds(float(np.linalg.norm(y+1j*l @ y)**2/4)))


def sample(trials=2_000_000, seed=751, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    x, _ = source.prepare()
    rows = rates(x)
    hits = np.random.default_rng(seed).binomial(trials, rows)
    error = sqrt(log(2*(3*len(TIMES)+4)/risk)/(2*trials))+1e-8
    model = fit(hits/trials, error)
    return dict(trials=trials, seed=seed, risk=risk, rates=rows, times=TIMES,
                hits=hits.tolist(), error=error, model=model, size=SIZE, wait=WAIT,
                forecast=[forecast(model["gain"], k) for k in (1, -1)])
