"""An exchange impulse that preserves every charge cut. See RING_MEMORY.md."""
import json

import numpy as np

from . import balance, charge_clock, meter_hand
from .latency import packet
from .law import BOOKINGS
from .load_signal import Visits

TRIALS = (0., .5, .6, .7, 5/6)


def reports(key, reverse=False):
    """Read through the stop. Use the sign mask and routes, never the sign outcomes."""
    _, _, signs, f, o, c, z, B = packet(key)
    visits = Visits(key, reverse=reverse)
    origins, hops = charge_clock.routes(visits, len(f))
    t, b = np.nonzero(signs)
    index = np.rec.fromarrays([t+1, b, origins[t, b], hops[t, b]],
                              names=['write', 'end', 'origin', 'hops'])
    paths = meter_hand.routes(visits, index)
    U, s, _ = np.linalg.svd(B, full_matrices=False)
    if s[-1] > 1.e-10 or s[-2] < 1.e-6:
        raise ValueError('unexpected ring dependence')
    U, s = U[:, :-1], s[:-1]
    carried = paths @ U/2
    arms = [carried[(t == i) & (hops[t, b] > 0)] for i in range(len(f))]
    return o @ U, c @ U, (balance.H*z @ B.T-f) @ U, arms, s


def blocks(opening, closing, correction, arms, s, cap=512):
    """Share adjacent meters within a block. Split the two copies at its boundaries."""
    start = 0
    while start < len(arms):
        end, size = start, 0
        while end < len(arms) and size+len(arms[end]) <= cap:
            size += len(arms[end])
            end += 1
        if start == end:
            raise ValueError('one write exceeds the cap')
        if size:
            data = np.vstack([opening[start], (closing[start:end-1]+opening[start+1:end])/2,
                              closing[end-1]])
            if start == 0:
                data[0] = 0.
            v = np.full(len(data), .5/balance.S)
            v[0] = 1./balance.S if start else 0.
            v[-1] = 1./balance.S
            yield np.diff(data, axis=0)+correction[start:end], v, arms[start:end], s
        start = end


def scores(residual, variance, arms, s):
    """Compress the Gaussian increments into one score per moving hand and its Gram matrix."""
    D = np.diff(np.eye(len(variance)), axis=0)
    common = (D*variance) @ D.T
    force = s**2*balance.H**2*balance.ALPHA/balance.S
    precision = np.linalg.inv(common+force[:, None, None]*np.eye(len(arms)))
    w = np.einsum('ijk,ki->ji', precision, residual)
    score = np.concatenate([a @ b for a, b in zip(arms, w, strict=True)])
    gram = np.block([[(a*precision[:, i, j]) @ b.T for j, b in enumerate(arms)]
                     for i, a in enumerate(arms)])
    return score, (gram+gram.T)/2


def half_logdet(matrix):
    return float(np.log(np.diag(np.linalg.cholesky(matrix))).sum())


def gain(score, gram, trials=TRIALS, scale=.25):
    """Lower bound on negative log lower-tail probability at each impulse magnitude."""
    G = np.eye(len(score))+2*scale*gram
    base = half_logdet(G)-scale*(score @ score)
    M = 2*scale*gram @ np.linalg.solve(G, gram)
    M = (M+M.T)/2
    out = []
    for trial in trials:
        off = trial**2*M
        np.fill_diagonal(off, 1.)
        out.append(base+.5*trial**2*np.trace(M)+half_logdet(off))
    return np.array(out)


def measure(key, cap=512):
    parts = [scores(*b) for b in blocks(*reports(key), cap=cap)]
    return dict(blocks=len(parts), hands=sum(len(a) for a, b in parts),
                gain=sum(gain(a, b) for a, b in parts).tolist())


def run():
    data = {s: measure(f'L{l}-{s}') for l, s in BOOKINGS if l == 2}
    def group(rows):
        return dict(hands=sum(x['hands'] for x in rows), blocks=sum(x['blocks'] for x in rows),
                    gain=np.sum([x['gain'] for x in rows], axis=0).tolist())
    return dict(settings=TRIALS, all=group(list(data.values())),
                shorter=group([row for s, row in data.items() if s != 6093]), histories=data)


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
