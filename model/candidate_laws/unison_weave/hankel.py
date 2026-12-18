"""Exact two-write sign-law witness and separate Weave record counts."""
from itertools import permutations
import json

import numpy as np

from ..chime import sphere
from ..unison_dwell.read import receive
from . import algebra, law


def coefficients(order):
    """Fourier coefficients of the ray projector after the given pulses.

    The newest index (-2 through 2) varies slowest. Conjugation uses
    opposite exponents on the right, with no complex conjugation in F_101.
    """
    p = algebra.PRIME
    ray = np.array([1, 0, 0, 1, 0], dtype=np.int64)
    block = (np.outer(ray, ray)*algebra.HALF % p)[None]
    for j in order:
        a, b = algebra.P[j], algebra.Q[j]
        sectors = (b, (algebra.EYE-a-b) % p, a)
        block = np.concatenate([
            sum(left @ block @ right for r, left in enumerate(sectors)
                for s, right in enumerate(sectors) if r-s == k) % p
            for k in range(-2, 3)
        ])
    return block.reshape(-1, 25)


def pivots(matrix):
    """Indices of independent rows, in input order, by modular elimination."""
    p = algebra.PRIME
    rows, basis = [], []
    for i, row in enumerate(matrix):
        v = row.copy()
        for k, u in basis:
            v = (v-v[k]*u) % p
        nz = np.flatnonzero(v)
        if len(nz):
            k = nz[0]
            rows.append(i)
            basis.append((k, v*pow(int(v[k]), -1, p) % p))
    return rows


def certificate(order):
    matrix = coefficients(order)
    # The last diagonal coordinate follows from equal block traces.
    rows = pivots(matrix)
    if len(rows) != 24:
        raise ArithmeticError('span differs')
    minor = algebra.determinant(matrix[rows, :-1])
    if not minor:
        raise ArithmeticError('vanishing minor')
    return dict(order=list(order), rank=len(rows), determinant=int(minor))


def identify(table, moments):
    """Interpolate ideal conditional probabilities on a nonsingular minor.

    Axes are the three middle bins, suffix and prefix. Each bin has moments
    of 1, cos(x), sin(x), cos(2x), sin(2x) in signed local angle coordinates.
    This assumes degree two and does not estimate a law from sparse counts.
    """
    if np.shape(table) != (5, 5, 5, 24, 24) or np.shape(moments) != (3, 5, 5):
        raise ValueError('expected a 24 by 24 minor at each middle bin triple')
    at_zero = [1, 1, 0, 1, 0]
    slope = [0, 0, 1, 0, 2]
    weights = [np.linalg.solve(w.T, np.array([at_zero, slope]).T).T
               for w in moments]

    def interpolate(slot):
        layers = table
        for j, w in enumerate(weights):
            layers = np.tensordot(w[int(slot == j)], layers, axes=1)
        return layers

    baseline = interpolate(None)
    return np.array([np.linalg.solve(baseline.T, interpolate(j).T).T
                     for j in range(3)])


def events(codes, length=2):
    """Mask at the final write, on a time by home by slot comparison table."""
    if length not in (2, 3):
        raise ValueError('expected two or three writes')
    w = np.asarray(codes, dtype=int)
    a, b, out = w//27, w//9 % 3, w//3 % 3
    changed = a != out
    ask = changed.any(axis=2)
    swap = (changed & ((a+b) % 2 == 1)).any(axis=2)
    # Before the quiet write the hand must have opened or just been reset.
    starts = np.ones_like(ask)
    starts[1:] = ask[:-1]
    hit = np.zeros_like(ask)
    ready = starts & ~ask
    if length == 2:
        hit[1:] = ready[:-1] & ask[1:] & ~swap[1:]
    else:
        hit[2:] = ready[:-2] & ~ask[1:-1] & ask[2:] & ~swap[2:]
    return hit


def trial(folder, entry):
    info, tape, signs, receipts = receive(folder)
    if (receipts != entry['receipts'] or info['passes'] != entry['writes']
            or info['stop_flags'][-1] == 3 or tape['rate'][:, :, 3].any()):
        raise ValueError('wrong history')
    t, n = signs.shape
    codes = sphere._codes(info).reshape(n, t, 3).transpose(1, 0, 2)
    hit, longer = events(codes), events(codes, 3)
    if np.any((hit | longer) & (np.abs(signs) != 1)):
        raise ValueError('missing endpoint sign')
    return dict(key=folder.name, writes=t, cases=int(hit.sum()),
                from_opening=int(hit[1:2].sum()), plus=int((signs[hit] > 0).sum()),
                three_writes=int(longer.sum()),
                first=[[int(j+1), int(i)] for j, i in np.argwhere(hit)[:1]])


def archive():
    manifest = json.loads((law.HERE/'manifest.json').read_bytes())
    keys = [f'L{l}-{s}' for l, s in law.BOOKINGS]
    if set(keys) != set(manifest):
        raise ValueError('incomplete archive')
    return [trial(law.HERE/'records'/key, manifest[key]) for key in keys]


if __name__ == '__main__':
    print(json.dumps([certificate(order) for order in permutations(algebra.FACE)]))
    print(json.dumps(archive(), indent=2))
