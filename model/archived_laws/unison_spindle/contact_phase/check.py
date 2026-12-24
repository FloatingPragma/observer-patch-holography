"""Independent check using the two participants at each contact in turn."""

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import reader
from .. import clock
from . import paths, placement


def direct(info, tape, elapsed, rates, *, audit=False):
    """Evolve every hand. Reconstruct the links from the lower participant's words."""
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    m = len(rates)
    hand = np.tile(reader.RESET[None, :, None], (grid.n, 1, m))
    w, basis = np.linalg.eigh((ports.H[1]+ports.H[ports.OPPOSITE[1]])[:3, :3])
    if elapsed.shape != (grid.n, 4, m):
        raise ValueError('incomplete hand settings')

    def advance(i, k):
        low, high = rates.T
        dt = elapsed[i, k]
        v = basis.conj().T@hand[i, :3]
        v *= np.exp(-1j*w[:, None]*(low*dt)[:, None, :])
        hand[i, :3] = basis@v
        hand[i, 3:] *= np.exp(-1j*high*dt)[:, None, :]

    reset = np.ones(grid.n, bool)
    for t in range(words.shape[1]):
        origin = np.arange(grid.n)
        swaps = np.zeros(grid.n, int)
        pulse = reader.pulses(ports.H[grid.port], (tape['lo'][t]-tape['hi'][t])/np.sqrt(12))
        if t == 0:
            link = pulse.copy()
            field = np.zeros_like(link)
        code = words[grid.pair[:, 0], t, grid.slot[:, 0]]
        gain = code//3 % 3-code//27
        exchange = (gain != 0) & ((code//27 + code//9 % 3) % 2 == 1)
        for edges in grid.visits:
            i, j = grid.pair[edges].T
            advance(i, grid.slot[edges, 0])
            advance(j, grid.slot[edges, 1])
            hand[i] = pulse[edges]@hand[i]
            hand[j] = reader.adjoint(pulse[edges])@hand[j]
            moved = edges[exchange[edges]]
            a, b = grid.pair[moved].T
            hand[a], hand[b] = reader.adjoint(link[moved])@hand[b], link[moved]@hand[a]
            origin[a], origin[b] = origin[b], origin[a]
            swaps[a], swaps[b] = swaps[b]+1, swaps[a]+1
        advance(np.arange(grid.n), 3)
        z = np.where(np.arange(grid.n) % 2, -1j, 1)
        prob = abs(hand[:, 0]+z[:, None]*hand[:, 3])**2/2
        ask = (words[:, t]//27 != words[:, t]//3 % 3).any(axis=1)
        keep = ask & reset[origin] & (swaps <= 1)
        yield (prob, origin, keep) if audit else prob
        reset = ask
        hand[ask] = reader.RESET[:, None]
        _, gradient = reader.loops_and_gradient(grid, link)
        field += gain[:, None, None]*reader.Y-reader.H*gradient
        link = link@reader.drift(field)


def compare(info, tape, chart, reports):
    """Include a post-test check at the positive witness from the fresh panel."""
    x = np.array([1., 0., .18, 53/64])
    y = np.array([0., 1., .64, 11/64])
    contacts = x+y*chart[:, :, None]
    gaps = np.diff(contacts, axis=1, prepend=0., append=1.)
    rates = clock.LOW*np.repeat([[1., clock.RHO], [0., 1.]], len(x), axis=0)
    answers = direct(info, tape, np.tile(gaps, 2), rates, audit=True)
    worst = 0.
    losses = np.zeros(len(x))
    for _, data, _, _ in reports:
        expected, origin, keep = next(answers)
        actual = np.concatenate([r['home'] for r in data.values()])
        np.testing.assert_array_equal(np.sort(actual), np.flatnonzero(keep))
        for tag in paths.ROUTES:
            rows = data[tag]
            if not len(rows):
                continue
            p, q = placement.probabilities(rows, tag, chart, x, y)
            np.testing.assert_array_equal(rows['start'], origin[rows['home']])
            model = np.column_stack((p.diagonal(axis1=1, axis2=2),
                                     np.repeat(q[:, None], len(x), axis=1)))
            residual = expected[rows['home'], :len(x)]-(rows['sign'][:, 0, None] > 0)
            losses += (residual**2).sum(axis=0)
            error = float(abs(expected[rows['home']]-model).max())
            if not error <= 1.e-7:
                raise ValueError(f'path {tag} failed the direct test by {error}')
            worst = max(worst, error)
    return worst, losses
