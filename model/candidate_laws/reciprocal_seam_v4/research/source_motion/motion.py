"""Receive moving signals at two pitches and forecast separate local launches."""

from math import log, sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from ..native_pairs import frequency
from . import guide

FIELDS = (0, -1)
MODES = (1, 2)
LOCAL = (2, 5, 17, 53)
LOCAL_SEED = 977
LOCAL_TRIALS = 2_000_000
TRIALS = 8_000_000


def counts(f, mode, **settings):
    orbital, _ = guide.prepare(f)
    port = guide.beam(mode, orbital)
    probes = block_diag(port[:, None], port[:, None])
    columns = guide.initial(port)
    h = guide.release(f, **settings)
    e, v = np.linalg.eigh(h)
    rows = []
    for t in frequency.TIMES:
        active = (v*np.exp(-1j*t*e)) @ v.conj().T
        p = guide.charge_records(active, columns, probes)
        rows.append(p[:, 0])
    return np.array(rows)


def fit(a, b):
    """Infer an intercept and slope of squared frequency, assuming the two-mode law."""
    m2 = (2*a[0]**2-b[1]**2, 2*a[1]**2-b[0]**2)
    g2 = ((b[0]**2-a[1]**2)/2, (b[1]**2-a[0]**2)/2)
    if min(m2[0], g2[0]) <= 0:
        raise ValueError("The two motion readings do not resolve a positive line")
    return dict(rest=tuple(map(sqrt, m2)), slope=tuple(map(sqrt, g2)))


def sample(trials=TRIALS, seed=971, **settings):
    rng = np.random.default_rng(seed)
    rates = 2*len(FIELDS)*len(MODES)*len(frequency.TIMES)
    eps = 2*sqrt(log(2*rates/.01)/(2*trials))+1e-7
    rows = []
    for f in FIELDS:
        readings = []
        for j in MODES:
            p = counts(f, j, **settings)
            k = rng.binomial(trials, p)
            interval = frequency.half_angle((k[:, 1]-k[:, 0])/trials, eps)
            readings.append(dict(mode=j, interval=interval, hits=k.tolist()))
        rows.append(dict(field=f, readings=readings,
                         **fit(*(r["interval"] for r in readings))))
    return dict(seed=seed, rates=rates, trials=trials, times=frequency.TIMES, error=eps,
                rows=rows)


def predict(data):
    """Use only the two measured bands. No access to contact, charge or port matrices."""
    out = []
    for row in data["rows"]:
        a, b = row["rest"]
        c, d = row["slope"]
        for hand in (1, -1):
            # Two signs on each receiver in the low orbital.
            h = np.diag([(a+b)/2, -(a+b)/2]*4)
            for i in range(4):
                for j, sign in ((i, 1), ((i+hand) % 4, -1)):
                    h[2*j, 2*i+1] = h[2*i+1, 2*j] = sign*(c+d)/2
            for t in LOCAL:
                u = expm(-1j*t*h)
                columns = u[:, 1::2]
                weights = abs(columns)**2
                blank = weights.sum(axis=1)
                loaded = blank+abs(u[:, 0])**2
                p = np.stack((blank, loaded))
                p[:, 1::2] = 1-p[:, 1::2]
                result = np.column_stack((p[:, ::2], p[:, 1::2]))
                error = 2*t*((b-a)/2+d-c)+1e-7
                out.append(dict(field=row["field"], hand=hand, count=t,
                                rates=result.tolist(), error=error))
    return out
