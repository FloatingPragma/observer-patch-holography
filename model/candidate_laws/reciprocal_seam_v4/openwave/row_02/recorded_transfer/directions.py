"""Directional order from a fixed odd detector on the same six homes."""

import argparse
import json
from itertools import product

import numpy as np
from scipy.linalg import expm

from . import detector as d, front, read

LEVEL = 10
EXTRA = "babababaaab"


def settings(length):
    """Integer directions (sqrt(3)x, sqrt(3)y, z) / 4**length."""
    if not 0 <= length <= 11:
        raise ValueError("Direction table supports lengths 0 to 11")
    seen = {(0, 0, 4**length): ""}
    layer = seen
    for _ in range(length):
        later = {}
        for (x, y, z), word in layer.items():
            a = (y, -x, z)
            b = ((3*x+z-2*y)//4, (x-z)//2, (3*x+z+6*y)//4)
            for point, letter in ((a, "a"), (b, "b")):
                if point not in seen:
                    later.setdefault(point, letter+word)
        seen.update(later)
        layer = later
    return seen


def cover():
    """Certify a finite angular net with integer lower tests on every grid point."""
    scale = 4**LEVEL
    vectors = np.array(list(settings(LEVEL)), dtype=np.int64)
    if not np.all((vectors**2) @ [3, 3, 1] == scale**2):
        raise ValueError("A detector left the unit sphere")
    directions = vectors*[1732, 1732, 1000]
    side = 32
    grid = np.array(list(product(range(-side, side+1), repeat=2)), dtype=np.int64)
    face = np.column_stack((grid, np.full(len(grid), side, dtype=np.int64)))
    # Dot products fit in int64. Use unbounded integers when squaring.
    floor = 962*scale
    for i, sign in product(range(3), (-1, 1)):
        points = np.roll(sign*face, i, axis=1)
        high = np.max(points @ directions.T, axis=1)
        square = (points*points).sum(axis=1)
        if any(h <= 0 or int(h)**2 < floor**2*int(n)
               for h, n in zip(high, square, strict=True)):
            raise ValueError("Uncovered direction")
    return .955


def apparatus(field, *, full=False):
    """Stage 2 to 5 by booked full swaps, use 35 and undo the staging."""
    s, _, _, basis = d.apparatus(field)
    if s.edges != ((0, 2), (4, 5), (0, 1), (2, 4), (3, 5)):
        raise ValueError("Wrong link order")
    identity = np.eye(len(s.words))
    swaps = [identity[p] for p in s.swaps]
    stage = swaps[1] @ swaps[3]
    gates = {}
    for key, edge, move in (("a", 0, identity), ("b", 4, stage)):
        h = s._generator((edge,))
        if full:
            h = 2*h-np.diag(s.electric)
        gates[key] = move.T @ expm(-1j*h) @ move
    return basis, (identity-swaps[0])/2, gates


def effects(field, words, *, full=False):
    """Evaluate every requested sequence with the full electric and exchange terms."""
    basis, odd, gates = apparatus(field, full=full)
    results = []
    for word in words:
        x = basis
        for letter in word:
            x = gates[letter] @ x
        results.append(x.conj().T @ odd @ x)
    return np.array(results)


def launches():
    """A comparison designed after the angular search, with two interior inputs."""
    u = np.array([-3., 4., -1.])/np.sqrt(26)
    q, s = d.ranges.Q, d.ranges.S

    def prepare(m, r):
        k = np.einsum("i,ijk->jk", [m, *r], d.ranges.PAULI)/2
        return q @ k @ q.T+(1-m)*d.ranges.pure(s)

    return [prepare(.5, np.zeros(3)), prepare(.5+.2*.98, -.2*u)]


def compare(counts):
    delta = read.rate(counts[1])-read.rate(counts[0])
    timing_pair = read.rate(counts[3])-read.rate(counts[2])
    err = 2*read.ERROR
    return dict(short_minimum=min(delta[:-1]), longer=delta[-1],
                timing_agrees=bool(max(abs(timing_pair)) <= err),
                separated=bool(min(delta[:-1]) > err and delta[-1] < -err))


def replay():
    words = [*settings(LEVEL).values(), EXTRA]
    margin = cover()
    (p, records, _), _ = d.instruments(0)
    pair = front.reflected(p, records[1, 0, 4]-records[0, 0, 4])
    reports, tables = [], []
    for field in (0, -1):
        rng = np.random.default_rng([d.SEED, abs(field), 3])
        counts, = d.sample([effects(field, words)], [*launches(), *pair], rng)
        reports.append(dict(field=field, cover=margin, **compare(counts)))
        tables.append(dict(field=field, words=words, clicks=counts))
    return reports, tables


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, data = replay()
    print(json.dumps(dict(summary=reports, records=data) if args.raw else reports,
                     default=lambda x: x.tolist(), indent=2))
