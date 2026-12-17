"""First arrival of the leading two charges. Read their orientation at the next contact."""

from itertools import pairwise

import numpy as np
from scipy.linalg import expm

from .. import charge as c
from .. import replay
from . import leading, phase, route, sampling, transfer, wave

REMOTE = 2**41
LOCAL = 2**37
SEED = 685931
ORDER = ("near", "extra", "far", "copy")


def stay(offset):
    """Stay at a contact beyond the receiver, relative to a spectator of the same price."""
    turns = transfer.table()
    price = (offset-3)**2/108
    return turns[offset+6, [5, 1], 4, 0]*np.exp(1j*price)


def passage(m):
    times = wave.schedule().crossings[7:]
    stop = int(times[0, m-1])
    required = m < 9 and bool(times[1, m] <= stop)
    left = np.sum(stop+.5-times[0, :m])
    right = (9-m)*stop+np.sum(times[1, :m]-.5)
    middle = stop+int(sum(times[0, :m]-times[1, :m]))
    assert left+middle+right == 10*stop
    return stop, (left, middle, right), required


def transit(offset, m=9):
    """Amplitude on both opposite orientations at their first joint arrival."""
    _, durations, required = passage(m)
    # (positive, lower) first, then (lower, positive).
    cuts = np.array([[offset-1, offset, offset-3], [offset-1, offset-4, offset-3]])
    prices = cuts**2/108
    g = c.release.RATE
    w = np.hypot(g, np.diff(prices, axis=1)/2)
    strength = np.prod(g*np.sin(w)/w, axis=1)**m
    angle = 2*m*(np.pi/2-g)-prices @ durations
    result = strength*np.exp(1j*angle)
    return result*stay(offset) if required else result


def sector(offset, colour, m=9):
    """Full two-charge calculation, without a projection before the terminal question."""
    path = route.PATH[7:]
    start = dict.fromkeys(path, 4)
    start.update({path[0]: colour, path[1]: 5})
    s = c.release.Sector(list(pairwise(path)), start, [offset]+[offset-3]*9)
    active = [tuple(k-7 for k in g if k >= 7) for g in wave.schedule().groups]
    gates = [expm(-1j*s._generator(group)) for group in active]
    v = np.eye(len(s.words))[:, [0, s.swaps[0][0]]]
    sites = list(map(s.owners.index, path[m:m+2]))
    words = np.array(s.words)[:, sites]
    target = [np.flatnonzero((words == pair).all(axis=1)).item()
              for pair in ((colour, 5), (5, colour))]
    for n in range(passage(m)[0]):
        assert np.max(abs(v[target])) < 1e-13
        v = gates[n % 4] @ v
    return v[target]


def detector(offset):
    """The Collider exchange used by both pairs immediately after the second phase."""
    a, b = transfer.table()[9+offset, 1, 5]
    d, e = transfer.table()[9+offset-4, 5, 1]
    return np.array([[a, e], [b, d]])


def trials(offset, rho, m=9, *, waits=(0, 1)):
    """Probabilities indexed by copy, sender phase, receiver phase and orientation."""
    prices = np.array([offset, offset-4])**2/108
    paths = [np.exp(-1j*(3+n)*prices) for n in waits]
    paths.extend([transit(offset, m)]*2)
    gate = detector(offset)
    series = []
    for name, k in zip(ORDER, paths, strict=True):
        bank = rho.copy()
        if name == "copy":
            bank[:, 0, 1] = bank[:, 1, 0] = 0
        data = np.empty((len(bank), 4, 4, 2))
        for i, a in enumerate(phase.PHASES):
            for j, b in enumerate(phase.PHASES):
                u = gate*(k*[a*b, 1])
                data[:, i, j] = np.diagonal(u @ bank @ u.conj().T, axis1=1, axis2=2).real
        np.testing.assert_allclose(data.sum(axis=-1), np.broadcast_to(
            data[:, :1, :1].sum(axis=-1), data.shape[:-1]), rtol=0, atol=1e-13)
        series.append(data)
    return series


def draw(rng, grid, rates, kept, m):
    scale = 2**(2*m)
    n = REMOTE if m else LOCAL
    values = grid.rates(rates*scale, 10**10)/scale
    counts = []
    attempts = []
    for j, p in enumerate(values):
        # Two independent uniform settings. The last category pools all losses.
        law = p.ravel()/16
        counts.append(rng.multinomial(n, [*law, 1-law.sum()]).tolist())
        attempts.append(int(n+rng.negative_binomial(n, round(float(kept[j % 2]), 11))))
    return dict(n=n, attempts=attempts, counts=counts)


def bank(offset):
    groups, kept = phase.pair_bank(offset)
    return sum(groups[k, 5] for k in (1, 2, 3)).transpose(0, 2, 1), kept


def sample(offset, rng, grid):
    rho, kept = bank(offset)
    return {name: draw(rng, grid, rates, kept, m)
            for name, rates, m in zip(ORDER, trials(offset, rho), (0, 0, 9, 9), strict=True)}


def report(grid):
    rng = np.random.default_rng(SEED)
    return dict(version=replay.VERSION, manifest=route.lens.stream.PIN, base=route.lens.BASE,
                path=list(route.PATH), delays=list(leading.DATES),
                runs=[sample(o, rng, grid) for o in (0, 1)])


if __name__ == "__main__":
    sampling.reproduce("pair", report, write=True)
