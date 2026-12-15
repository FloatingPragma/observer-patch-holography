"""Independent 4 by 4 by 4 receiver array for the three-axis prediction."""

from math import sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE
from ..charged_words.words import N, group

SIZE = 4
ORIGIN = (0, 0, 0)
PATTERN = (-1, 1, 1)
COUNT = 11


def move(x, j):
    return x[..., np.argsort(group().table[j])]


def act(x):
    """No momentum, spectral formula or effective spin matrix enters the contact."""
    w = group()
    a, b = x[..., 0, :], x[..., 1, :]
    out = np.zeros_like(x)
    for vertex in w.vertices:
        out[..., 0, :] += (a+move(a, vertex))/12
        out[..., 1, :] -= (b+move(b, vertex))/12
    for axis, j in enumerate((w.first, w.second, w.third)):
        for direction in (1, -1):
            # The output at the next address receives the forward flag.
            f = b+1j*direction*move(b, j)
            r = a+1j*direction*move(a, j)
            out[..., 0, :] += (f-np.roll(f, direction, axis=axis))/6
            out[..., 1, :] += (r-np.roll(r, -direction, axis=axis))/6
    return RATE*out


def ports(pattern):
    """Launch with relative quarter turns between adjacent sites."""
    w = group()
    phase = 1j**np.einsum("i,ijkl->jkl", pattern, np.indices((SIZE,)*3))
    for rail in range(2):
        for j in (w.unit, w.second):
            word, _ = w.prepare(1, j)
            x = np.zeros((*phase.shape, 2, N), complex)
            x[..., rail, :] = phase[..., None]*word/np.sqrt(phase.size)
            yield x


def replay(pattern=PATTERN):
    inputs = [*ports(ORIGIN), *ports(pattern)]
    columns = np.column_stack([x.ravel() for x in inputs])
    images = np.column_stack([act(x).ravel() for x in inputs])
    h = columns.conj().T @ images
    residual = float(np.linalg.norm(images-columns @ h))
    if residual > 1e-10 or np.linalg.norm(h-h.conj().T) > 1e-12:
        raise ValueError("The chosen detector inputs did not close")
    e, vectors = np.linalg.eigh(h)
    sea = vectors[:, :4]

    def read(loaded, reader, t=0):
        q, r = np.linalg.qr(np.column_stack([sea, loaded]))
        sum_port = reader.conj() @ expm(-1j*t*h)
        return dict(reference=float(np.linalg.norm(sum_port @ sea)**2),
                    occupied=float(np.linalg.norm(sum_port @ q)**2),
                    success=float(abs(r[-1, -1])**2))

    x = np.eye(8)
    packet = (x[0]+x[4])/sqrt(2)
    return dict(residual=residual, arrival=read(packet, packet, COUNT),
                spin=read(x[4], (x[6]+x[7])/sqrt(2)), prices=e.tolist())


def test_forecast(receipt, seed=659):
    if (tuple(np.array(PATTERN)*np.pi/2) != receipt["pitch"] or receipt["count"] != COUNT):
        raise ValueError("The forecast covers a different launch")
    r = replay()
    other = replay(tuple(-x for x in PATTERN))
    actual = dict(arrival=r["arrival"]["occupied"], reference=r["spin"]["reference"],
                  occupied=r["spin"]["occupied"], opposite=other["spin"]["occupied"])
    n = receipt["trials"]
    rng = np.random.default_rng(seed)
    hits = {key: int(rng.binomial(n, rate)) for key, rate in actual.items()}
    risk_width = receipt["error"]
    if any(not receipt["prediction"][name][0]-risk_width <= count/n
           <= receipt["prediction"][name][1]+risk_width for name, count in hits.items()):
        raise ValueError("Site arrivals contradict the forecast")
    return dict(seed=seed, actual=actual, hits=hits, forward=r, reverse=other)
