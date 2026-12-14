"""One-particle recoil by comparing the extra input with an identically kicked reference."""

from math import asin, ceil, floor, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from .contacts import MOVING, REST, port
from .occupied import band, settings

QUADRATURES = np.array([1., -1., 1j, -1j])
DELAYS = (1, 4, 16, 64, 256, 1024)


def experiment(s, q=MOVING[0], *, hole=False, delays=DELAYS, fitted=None):
    """Retain the common occupied inputs in every reported probability."""
    full = s.dim == 10
    v = np.column_stack([port(k, full) for k in (REST, q)])
    h = v.conj().T @ (s.h @ v)
    if np.linalg.norm(s.h @ v-v @ h) > 1e-10:
        raise ValueError("Selected detector modes leak")
    d, g = settings(s) if fitted is None else fitted
    # Other momenta stay orthogonal to every detector.
    occupied = np.zeros((8, 4), complex)
    occupied[2:4, :2] = np.eye(2)
    occupied[4:, 2:] = np.linalg.eigh(band(q, d, g))[1][:, :2]
    i = 2 if hole else 0
    x, y = np.eye(8)[[i, i+4]]
    incoming = occupied[:, 1:] if hole else np.column_stack([occupied, x])
    u = np.eye(8)
    u[np.ix_([i, i+4], [i, i+4])] = np.array([[1., -1.], [1., 1.]])/sqrt(2)
    detector = (x + QUADRATURES[:, None]*y)/sqrt(2)
    step = expm(-1j*h)
    tables = {}
    for t in sorted({i for delay in delays for i in (delay-1, delay, delay+1)}):
        reading = detector.conj() @ np.linalg.matrix_power(step, t) @ u
        tables[t] = np.array([(abs(reading @ launch)**2).sum(axis=1)
                              for launch in (occupied, incoming)])
    return tables


def read(tables, allowance, delays=DELAYS):
    """Recover the signed offset directly from three adjacent complex contrasts."""
    if not delays or not 0 < allowance < .1:
        raise ValueError("Unresolved recoil readings")
    err = 4*sqrt(2)*allowance
    bound = 4*err+2*err**2
    contrast = {}
    for t, table in tables.items():
        p = np.asarray(table, dtype=float)
        if (not isinstance(t, int) or t < 0 or p.shape != (2, 4)
                or not np.all((-allowance <= p) & (p <= 1+allowance))):
            raise ValueError("Invalid binary load reports")
        value = (p[1]-p[0]) @ QUADRATURES
        if abs(value) > 1+err:
            raise ValueError("Impossible contrast")
        contrast[t] = value
    low, high = -pi/2, pi/2
    least, most = 0., 1.
    for n in sorted(delays):
        if n < 1 or any(i not in contrast for i in (n-1, n, n+1)):
            raise ValueError("Missing neighbour of delay")
        z = contrast[n]**2 - contrast[n-1]*contrast[n+1]
        least, most = max(least, abs(z)-bound), min(most, abs(z)+bound)
        if abs(z) <= bound or least > most:
            raise ValueError("Unresolved or changing recoil visibility")
        angle, radius = np.angle(z), asin(bound/abs(z))
        first = ceil((2*n*low-angle-radius)/(2*pi))
        last = floor((2*n*high-angle+radius)/(2*pi))
        if first != last:
            raise ValueError("Missing or ambiguous recoil continuation")
        theta = angle+first*2*pi
        low = max(low, (theta-radius)/(2*n))
        high = min(high, (theta+radius)/(2*n))
    return float(low), float(high)


def sample(s, trials=100_000, seed=311, risk=.01):
    """One simultaneous family covering both signs and all four detector phases."""
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Use a positive sample size and a risk in (0,1)")
    rng = np.random.default_rng(seed)
    guard = 1e-10
    output = dict(trials=trials, seed=seed, risk=risk)
    for name in ("extra", "hole"):
        tables = experiment(s, hole=name == "hole")
        error = sqrt(log(2*2*8*len(tables)/risk)/(2*trials)) + guard
        if any(min(v.ravel()) < -guard or max(v.ravel()) > 1+guard for v in tables.values()):
            raise ValueError("Invalid calculated probability")
        hits = {t: rng.binomial(trials, np.clip(v, 0, 1)) for t, v in tables.items()}
        output[name] = dict(ideal=read(tables, guard),
                            sampled=read({t: h/trials for t, h in hits.items()}, error),
                            hits={t: h.tolist() for t, h in hits.items()})
    return output
