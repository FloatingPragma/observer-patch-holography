"""Find repeated exchanges, and trace every local hand between their resets."""
from collections import defaultdict
from typing import NamedTuple

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...unison_loom import balance, reader
from .. import clock, clock_trial as trial
from . import replay, terminal


class Interval(NamedTuple):
    length: int
    source: int
    target: int
    charge: int
    start: int
    end: int


def counts(grid, stop):
    """The first measurement from graph distance d enters version d+1."""
    edges = np.zeros((grid.n, grid.n))
    edges[tuple(grid.pair.T)] = 1
    dist = shortest_path(edges, directed=False, unweighted=True)
    by_gap = np.stack([np.bincount(r.astype(int), minlength=stop)[:stop] for r in dist])
    return by_gap.T.cumsum(axis=0)


def repeats(d, home, tags, origins):
    """Require one exchange on both routes, with the charge retained on arrival."""
    end = d['receiver']
    label = d['write']
    singles = np.flatnonzero(tags[:, 2] == 1)
    routes = {(label[i], home[i], end[i]):i for i in singles}
    events = defaultdict(list)
    for (t, a, b), j in routes.items():
        charge = tags[j, 1]
        if charge and (t, b, a) in routes:
            if tags[routes[t, b, a], 1]:
                raise ValueError('missing unit load on reverse path')
            events[a, b, charge].append(t)
    choices = [Interval(ts[-1]-ts[0], a, b, q, ts[0], ts[-1])
               for (a, b, q), ts in events.items() if len(ts) >= 2]
    selected, used = [], set()
    for row in sorted(choices, reverse=True):
        pair = [row.source, row.target]
        if np.any(origins[row.end-1, pair] < 2*origins[row.start-1, pair]):
            continue
        if not used.intersection(pair):
            selected.append(row)
            used.update(pair)
    return selected, len(choices)


def indices(d, home, station, start, end):
    """Check that the signs attributed to this station cover its interval exactly."""
    use = np.flatnonzero((home == station) & (start < d['write']) & (d['write'] <= end))
    ends = d['write'][use]
    if not len(use) or ends[-1] != end or not np.array_equal(
            ends-d['age'][use], np.r_[start, ends[:-1]]):
        raise ValueError('missing or duplicated local interval')
    return use


def meters(info, tape, pairs, history):
    """Use only the two off-axis contacts, omitting shared meters entirely."""
    slot = balance.endpoints(info)[0]
    opening = (tape['lo']+tape['hi'])/2
    residual = opening[1:]-tape['close'][:-1]
    stations = {a for p in pairs for a in (p.source, p.target)}
    local = {a: [e for b, e in zip(info['partners'][a], slot[a], strict=True)
                 if b not in stations] for a in stations}
    rows = []
    for p in pairs:
        for role, a in enumerate((p.source, p.target)):
            half = p.length//2
            for edge in local[a]:
                for n in range(half):
                    for late, i in enumerate([p.start+n, p.end-half+n]):
                        rows.append((role, late, residual[i-1, edge], history[i, a]))
    return rows


def panel(info, tape, hands, other, angles):
    grid = reader.layout(info)
    n = min(len(hands), clock.STOP)
    mask = hands[:n] != 0
    data = clock.design(info, tape['lo'][:n]-tape['hi'][:n], mask.astype(int))
    home, tags = trial.routes(info, grid, data, mask)
    take = data['write'] <= terminal.WIDTH
    data, home, tags = data[take], home[take], tags[take]
    origins = counts(grid, min(n, terminal.WIDTH))
    pairs, candidates = repeats(data, home, tags, origins)
    history = np.cbrt(origins/grid.n)
    noise = meters(info, tape, pairs, history)
    changing = replay.direct(info, tape, angles, scale=history, all_signs=True)
    if len(changing) != len(data):
        raise ValueError('incomplete timing record')
    answers = np.stack([z[data['write']-1, data['receiver']] > 0
                        for z in (hands, other)], axis=1)
    rows = [[], []]
    for p in pairs:
        for group, a in zip(rows, (p.source, p.target), strict=True):
            group.extend(indices(data, home, a, p.start, p.end))
    if len(set(rows[0]+rows[1])) != sum(map(len, rows)):
        raise ValueError('reused clock sign')
    selected = [(data[i], answers[i], changing[i]) for i in rows]
    example = None
    if pairs:
        p = pairs[0]
        sites = [p.source, p.target]
        example = dict(record=list(map(int, p)),
                       origins=origins[[p.start-1, p.end-1]][:, sites].tolist())
    details = dict(repeats=candidates, pairs=len(pairs), longest=example,
                   labels=int(sum(p.length for p in pairs)), signs=list(map(len, rows)))
    return details, selected, noise
