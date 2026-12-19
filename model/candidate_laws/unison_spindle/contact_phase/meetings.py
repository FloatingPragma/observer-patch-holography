"""Test additive elapsed comparisons on the delivered order at every home."""

from collections import Counter
from fractions import Fraction

import numpy as np
from scipy import optimize, sparse


def index(peer):
    """The two names of an appointment must be reciprocal and unique."""
    n = len(peer)
    if peer.shape != (n, 3) or peer.min() < 0 or peer.max() >= n:
        raise ValueError('incomplete agenda')
    home = np.arange(n)[:, None]
    if np.any(np.diff(np.sort(peer), axis=1) == 0) or (peer == home).any():
        raise ValueError('repeated or self appointment')
    edges = np.stack((np.minimum(home, peer), np.maximum(home, peer)), axis=-1)
    pairs, labels, counts = np.unique(edges.reshape(-1, 2), axis=0, return_inverse=True,
                                      return_counts=True)
    if not (counts == 2).all():
        raise ValueError('unpaired meetings')
    return pairs, labels.reshape(n, 3)


def estimate(n, i, j):
    """Linear program for a common upper bound on the comparisons, each at least one."""
    diff = sparse.eye(n, format='csr')[j]-sparse.eye(n, format='csr')[i]
    ones = np.ones(len(i))
    matrix = sparse.bmat([[-diff, None], [diff, sparse.csr_matrix(-ones[:, None])]])
    result = optimize.linprog(np.r_[np.zeros(n), 1.], matrix, np.r_[-ones, 0*ones])
    if not result.success:
        raise ValueError('no increasing assignment')
    # A simple tight cycle has at most n edges. Check the guess independently.
    return Fraction(result.fun).limit_denominator(n)


def cycle(source, target, tick):
    """Find a cycle in the tight edges by peeling vertices with no predecessor."""
    live = np.ones(len(tick), bool)
    for _ in range(len(tick)):
        incoming = np.full(len(tick), -1)
        incoming[target[live[source]]] = source[live[source]]
        keep = incoming >= 0
        if not keep.any():
            break
        if np.array_equal(live, keep):
            seen, trail = {}, []
            node = int(keep.argmax())
            while node not in seen:
                seen[node] = len(trail)
                trail.append(node)
                node = int(incoming[node])
            return [node]+trail[seen[node]:][::-1]
        live = keep
    raise ValueError('missing a tight closed walk')


def solve(peer):
    """Return the earliest nonnegative times, with exact upper and lower certificates."""
    pairs, ids = index(peer)
    n = len(pairs)
    i, j = ids[:, :-1].ravel(), ids[:, 1:].ravel()
    ratio = estimate(n, i, j)
    d, p = ratio.denominator, ratio.numerator
    if not 1 <= d <= p <= n:
        raise ValueError('impossible gap ratio')
    start, end = np.r_[i, j], np.r_[j, i]
    steps = np.repeat([d, -p], len(i))
    # Every feasible nonnegative vector dominates every iterate.
    tick = np.zeros(n, int)
    for _ in range(n):
        required = tick[start]+steps
        if (tick[end] >= required).all():
            break
        np.maximum.at(tick, end, required)
    gaps = tick[j]-tick[i]
    if gaps.min() != d or gaps.max() != p or tick.min() != 0:
        raise ValueError('failed integer certificate')
    tight = tick[end]-tick[start] == steps
    walk = cycle(start[tight], end[tight], tick)
    change = np.diff(tick[walk])
    up, down = int(sum(change > 0)), int(sum(change < 0))
    if down == 0 or Fraction(up, down) != ratio:
        raise ValueError('wrong obstruction')
    return tick[ids], dict(low=d, high=p, span=int(tick.max()), up=up, down=down,
                           walk=pairs[walk].tolist())


def check_leg(peer, leg):
    a, b, c, d = (leg[k] for k in ('source', 'peer', 'middle', 'target'))
    k = leg['slot']
    if (k not in (1, 2) or peer[a, 0] != b or peer[b, :2].tolist() != [a, c]
            or peer[c, :2].tolist() != [b, d] or peer[d, k] != c):
        raise ValueError('different local contact order')
    return a, b, c, d, k


def relay(peer, ticks, event):
    """Close the loop both through the intermediates and at the two endpoints."""
    a, b, c, d, k = check_leg(peer, event['out'])
    e, f, g, h, m = check_leg(peer, event['back'])
    if a != h or d != e or len({a, b, c, d, f, g}) != 6:
        raise ValueError('not a six-home return')
    wait_start = ticks[d, k]-ticks[d, 0]
    launch_end = ticks[a, m]-ticks[a, 0]
    forward = ticks[d, k]-ticks[a, 0]
    backward = ticks[a, m]-ticks[d, 0]
    loop = ticks[[b, c, f, g], 1]-ticks[[b, c, f, g], 0]
    if (loop[:2].sum() != forward or loop[2:].sum() != backward
            or loop.sum() != launch_end+wait_start):
        raise ValueError('clock sum depends on the route')
    return dict(report=event['t']+1, homes=[a, d], last=[k+1, m+1],
                outward=int(forward), inward=int(backward), sum=int(loop.sum()),
                span=int(ticks.max()))


def survey(agendas, cases=None):
    counts, records, events = Counter(), {}, []
    for key, peer in agendas.items():
        ticks, record = solve(peer)
        counts[str(Fraction(record['high'], record['low']))] += 1
        records[key] = record
        if cases is not None:
            events.extend(dict(key=key, **relay(peer, ticks, event)) for event in cases[key])
    least, most = [pick(records, key=lambda k: records[k]['high']/records[k]['low'])
                   for pick in (min, max)]
    return dict(starts=len(agendas), spread=dict(sorted(counts.items(), key=lambda p: Fraction(p[0]))),
                examples={k: records[k] for k in dict.fromkeys((least, most))}, events=events)
