"""What part of a moving link do Loom's carried signs read? See HAND_SOURCE.md."""
import json

import numpy as np

from . import charge_clock, clock_fit, flight, flight_hand, reader
from .latency import packet
from .law import BOOKINGS, HERE
from .score import WINDOW


def alternatives(info, diff, mask, C):
    """Replace only the central phase accumulated after initialization."""
    mesh = reader.layout(info)
    prediction = reader.replay(info, dict(lo=diff/2, hi=-diff/2), mask, stop=WINDOW)
    # Right drift of the triplet determinant, before the next write.
    e = prediction['electric']
    theta = reader.H*np.cumsum(np.vstack([np.zeros_like(e[:1]), e[:-1]]), axis=0)
    # Signed cycle voltage starting in the direction of each contact.
    sides = np.nonzero(C)[1].reshape(len(C), 2)
    edges = np.arange(len(C))[:, None]
    ring = (theta @ C)[:, sides]*C[edges, sides]
    D = np.zeros((mesh.n, len(C)))
    D[mesh.pair[:, 0], np.arange(len(C))] = 1
    D[mesh.pair[:, 1], np.arange(len(C))] = -1
    if np.any(D @ C):
        raise ValueError('open compensation path')
    potentials = np.linalg.solve((D @ D.T)[:-1, :-1], (theta @ D[:-1].T).T)
    return dict(stop=np.zeros_like(theta), opposite=-theta, actual=theta,
                first=ring[:, :, 0], second=ring[:, :, 1], transverse=theta-potentials.T @ D[:-1])


def sample(key):
    info, tape, signs, _, _, _, _, B = packet(key)
    targets = flight_hand.seams(info, B, True)
    take = flight_hand.select(info, B, flight.tracks(key), targets)
    d, _ = charge_clock.read(key, WINDOW)
    mesh = reader.layout(info)
    slots = {tuple(pair): edge for edge, pair in enumerate(mesh.pair)}
    t = d['write']-1
    fwd, back = take[t, d['end']].T
    if np.any((fwd >= 2) & (~d['survived'] | (d['hops'] != 1))) or np.any(
            (back >= 2) & (d['hops'] != 1)):
        raise ValueError('selected a different carrier')
    keep = (d['hops'] == 1) & (t > 0)
    d = d[keep]
    a, b = d['origin'], d['end']
    indices = [slots[min(i, j), max(i, j)] for i, j in zip(a, b, strict=True)]
    diff = tape['lo']-tape['hi']
    phases = alternatives(info, diff, signs != 0, np.sign(B))
    paths = {name: x[t[keep], indices]*np.sign(b-a)*5/6 for name, x in phases.items()}
    select = dict(forward=fwd[keep] >= 2, back=back[keep] >= 2,
                  surviving=d['survived'], single=d['charge'] == 0)
    return d, paths, select


def scan(d, paths, ref, clock_bins=256, mix_bins=64):
    """Upper bound every log likelihood over a free clock and optional bypass fraction."""
    reference = clock_fit.score(d, ref)
    a = np.where(d['plus'], d['offset'], 1-d['offset'])
    z = np.where(d['plus'], d['cross'], -d['cross'])
    angles = np.arange(clock_bins)*2*np.pi/clock_bins
    clocks = np.exp(-1j*np.outer(angles, d['age']))
    bound = {}
    for name in ['actual', 'opposite', 'stop', 'transverse', 'bypass']:
        if name == 'bypass':
            delta = paths['second']-paths['first']
            candidates = paths['first']+np.outer((np.arange(mix_bins)+.5)/mix_bins, delta)
            radius = np.abs(delta)/(2*mix_bins)
        else:
            candidates, radius = paths[name][None], 0.
        remainder = abs(z)*(np.pi*d['age']/clock_bins+radius)
        best = -np.inf
        for trial in candidates:
            # The interference term is x* y. On a forward crossing the centre
            # multiplies it by exp(-i*5*theta/6). Keep both traceless blocks.
            c = z*np.exp(1j*(paths['actual']-trial))
            upper = a+(clocks*c).real+remainder
            if np.any(upper <= 0):
                raise ValueError('invalid sign bound')
            best = max(best, float(np.log(np.minimum(1., upper)).sum(1).max()))
        bound[name] = reference-best-1e-8
    return dict(n=len(d), log_gain_lower=bound)


def panel(parts, name, reference, **opts):
    rows = [(d[s[name]], {k: v[s[name]] for k, v in paths.items()}) for d, paths, s in parts]
    data = np.concatenate([d for d, _ in rows])
    paths = {k: np.concatenate([p[k] for _, p in rows]) for k in rows[0][1]}
    return scan(data, paths, reference, **opts)


def run():
    parts = {s: sample(f'L{l}-{s}') for l, s in BOOKINGS if l == 2}
    ref = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    return {group: {k: panel(rows, k, ref) for k in ['forward', 'back', 'surviving', 'single']}
            for group, rows in [('all', list(parts.values())),
                                ('shorter', [v for k, v in parts.items() if k != 6093])]}


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
