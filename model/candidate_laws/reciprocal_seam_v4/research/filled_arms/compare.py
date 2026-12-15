"""One preparation carries both the stationary transfer and its price reference."""

import numpy as np

from .arms import central, ports, rotate


def moving(s):
    """Populate the odd sites. Read two even ports at one and two counts."""
    outputs = [s.wait(s.launch(), t) for t in (1, 2)]
    rates = []
    for line in (1, 2):
        even, _ = ports(s.n, line)
        rates.append([s.rate(v, even) for v in outputs])
    return np.array(rates)


def matched(n, line=1):
    return tuple(zip(ports(n, line), ports(n, line, arm=1), strict=True))


def together(s, line=1):
    """Use a spare direction to compare the arm offsets on the same release."""
    a, b = central(s.n)
    (x, y), (_, z) = matched(s.n, line)
    u = rotate(a, b, np.pi/4) @ rotate(x, y, np.pi/4) @ rotate(y, z, np.pi/2)
    return s.prepare(s.launch(), u)


def clock(s, state, t, line=1):
    u = s.wait(state, t)

    def reports(pair):
        a, b = pair
        return [s.rate(u, (a+p*b)/np.sqrt(2)) for p in (1, -1, 1j, -1j)]

    return np.array([reports(ab) for ab in (central(s.n), *matched(s.n, line))])


def filling_rotation(n, angles):
    if len(angles) != n//2:
        raise ValueError("One turn per mobile doublet required")
    u = np.eye(2*n)
    for arm in (0, 1):
        for line, angle in enumerate(angles, 1):
            a, b = ports(n, line, arm)
            u = rotate(a, b, angle) @ u
    return u


def fill(s, angles):
    return s.prepare(s.launch(), filling_rotation(s.n, angles))


def recoil(s, angles, line, arm, stops):
    """Compare opposite turns of the extra lower or hole by a single end load."""
    ref = filling_rotation(s.n, angles)
    a, b = central(s.n)
    pair = rotate(a, b, np.pi/2) @ ref
    wave = ref @ tuple(ports(s.n, line, arm))[arm]
    root = (a, b)[arm]
    detector = s.filled[:, 0 if arm == 0 else -1]
    rows = []
    for sign in (1, -1):
        state = s.prepare(s.launch(), rotate(wave, root, sign*np.pi/4) @ pair)
        rows.append([abs(s.wait(state, t))**2 @ detector for t in stops])
    return np.array(rows).T


def subtract_work(s, line=1, initial=None):
    """Difference of two measured work increments with equal central transfer."""
    a, b = central(s.n)
    (x, y), (_, z) = matched(s.n, line)
    state = s.launch() if initial is None else initial

    def change(v, p, q):
        u = s.prepare(v, rotate(p, q, np.pi/2))
        return tuple(i-j for i, j in zip(s.work(u), s.work(v), strict=True))

    # For the price reference, provision a full even port at right, empty at left.
    # This bank uses the sharp preparation so the right odd port is full.
    ready = s.prepare(s.launch(), rotate(y, z, np.pi/2))
    test, ref = change(state, a, b), change(ready, x, y)
    return tuple(i-j for i, j in zip(test, ref, strict=True))
