"""First-report paths from two verified panels of complete, paired settlements."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from ..registration import split
from ..surface_recovery.collect import PANELS, manifests

# j and k count appointments from one. The label 00 means no exchange.
ROUTES = ('00', *(f'{j}{k}' for j in (1, 2, 3) for k in (1, 2, 3)))
ROW = [('home', int), ('start', int), ('departure', int), ('arrival', int),
       ('port', int, (5,)), ('angle', float, (5,)), ('sign', np.int8, (2,))]


def gaps(route):
    if route == '00':
        return (0, 1, 2, 3)
    j, k = map(int, route)
    return (*range(j), *range(k, 4))


def extract(info, tape, spindle, loom):
    layout = reader.layout(info)
    words = sphere._codes(info).reshape(layout.n, -1, 3)[:, 0].astype(int)
    return select(layout, words, tape['lo'][0]-tape['hi'][0],
                  np.column_stack((spindle[0], loom[0])), np.ones(layout.n, bool))


def select(layout, words, contrast, receive, reset, links=None):
    """For a singly exchanged hand use the sender prefix and the receiver suffix."""
    n = layout.n
    before, peer, after = words//27, words//9 % 3, words//3 % 3
    exchange = (abs(peer-before) == 1) & (after != before)
    ask = (before != after).any(axis=1)
    np.testing.assert_array_equal(receive != 0, np.column_stack((ask, ask)))
    local = np.full((n, 3), -1)
    i, j = layout.pair.T
    a, b = layout.slot.T
    local[i, a] = local[j, b] = np.arange(len(i))
    if (local < 0).any():
        raise ValueError('incomplete appointments')
    np.testing.assert_array_equal(exchange[i, a], exchange[j, b])
    other = (i+j)[local]-np.arange(n)[:, None]
    remote = (a+b)[local]-np.arange(3)
    side = np.where(other > np.arange(n)[:, None], 1, -1)
    angle = contrast[local]*side/np.sqrt(12)
    start, departure = np.nonzero(exchange & (exchange.cumsum(axis=1) == 1))
    end, arrival = other[start, departure], remote[start, departure]
    # The next hand may leave the sender. Only a later swap at the
    # recipient changes the outcome of this path.
    last = exchange[:, ::-1].cumsum(axis=1)[:, ::-1][end, arrival] == 1
    end, arrival = end[last], arrival[last]
    start, departure = start[last], departure[last]
    if len(set(end.tolist())) != len(end) or not ask[end].all():
        raise ValueError('missing or repeated hand')
    result = {}
    for route in ROUTES:
        if route == '00':
            src = dst = np.flatnonzero(ask & ~exchange.any(axis=1))
            p, q = 3, 3
        else:
            p, q = map(int, route)
            keep = (departure == p-1) & (arrival == q-1)
            src, dst = start[keep], end[keep]
        keep = reset[src]
        src, dst = src[keep], dst[keep]
        dtype = ROW if links is None else ROW+[('at', int), ('link', complex, (5, 5))]
        rows = np.zeros(len(dst), dtype)
        rows['home'], rows['start'] = dst, src
        rows['departure'], rows['arrival'] = before[src, 0], after[dst, -1]
        rows['sign'] = receive[dst]
        count = p+3-q
        edges = np.column_stack((local[src, :p], local[dst, q:]))
        rows['port'][:, :count] = layout.port[edges]
        rows['angle'][:, :count] = np.column_stack((angle[src, :p], angle[dst, q:]))
        if route != '00' and links is None:
            # At the first opening the link is the contact pulse itself.
            rows['angle'][:, p-1] *= 2
        elif route != '00':
            block = links[edges[:, p-1]]
            rows['at'] = p
            rows['link'] = np.where((src < dst)[:, None, None], block, reader.adjoint(block))
        result[route] = rows
    return result, int(ask.sum())


def part(args):
    bank, folder, name, dest = args
    keys = PANELS[bank][0][name]
    records = split.deliveries(folder/name, keys=keys, manifests=manifests(bank)[name])
    observations, totals = zip(*(extract(info, tape, first, second)
                                 for _, info, tape, first, second in records), strict=True)
    by_route = {tag: np.concatenate([o[tag] for o in observations]) for tag in ROUTES}
    np.savez(dest/f'{bank}-{name}.npz', **by_route, totals=totals)
    return bank, name, sum(totals)


def collect(roots, dest, workers):
    dest.mkdir(parents=True, exist_ok=False)
    jobs = [(bank, folder, name, dest) for bank, folder in enumerate(roots)
            for name in PANELS[bank][0]]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for record in pool.map(part, jobs):
            print(record, flush=True)


def read(folder):
    by_route = {tag: [] for tag in ROUTES}
    totals = []
    for bank, (groups, _) in enumerate(PANELS):
        for name in groups:
            with np.load(folder/f'{bank}-{name}.npz') as raw:
                totals.append(raw['totals'])
                for tag in ROUTES:
                    by_route[tag].append(raw[tag])
    return {k: np.concatenate(v) for k, v in by_route.items()}, np.concatenate(totals)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path)
    parser.add_argument('second', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    collect((args.first, args.second), args.out, args.workers)
