"""Check the Killed-Laplacian contact mount against the actual pre-exposure journals."""

from collections import Counter
import numpy as np
from door import PAIR


def measured_edges(a, z):
    """Keep only real book entries. Check measured traffic in both directions on every working side."""
    ids = list(map(int, np.flatnonzero(a.active)))
    pos = {u: i for i, u in enumerate(ids)}
    sink = len(ids)
    assert int(a.bea) == PAIR[1] and ids[:6] == list(range(6))
    counts = {}
    edges = []
    outward = Counter()
    for u in ids:
        ops = z.tape[z.start[u] : z.start[u] + z.debit[u] + z.credit[u]]
        assert len(ops) == z.debit[u] + z.credit[u]
        side = ops & 7
        counts[u] = [ops[side == k] >> 3 for k in range(6)]
        row = []
        for j, v in enumerate(a.near[u]):
            v = int(v)
            assert len(counts[u][j]) > 0 and (v in pos or v == a.sink)
            row.append(pos.get(v, sink))
            if v == a.sink:
                outward[u] += len(counts[u][j])
        edges.append(row)
    pairs = 0
    min_observed = None
    for u in ids:
        for j, v in enumerate(a.near[u]):
            v = int(v)
            if v == a.sink:
                continue
            slot = a.priority[v].tolist().index(u)
            paid = counts[u][j]
            assert np.array_equal(paid, counts[v][3 + slot])
            assert u in a.near[v]
            pairs += len(paid)
            min_observed = (
                len(paid) if min_observed is None else min(len(paid), min_observed)
            )
    return (
        ids,
        edges,
        dict(
            matchedPriorWorkingTickets=pairs,
            smallestWorkingSideExposure=min_observed,
            outletPayments=sum(outward.values()),
            outletSides=sum(r.count(sink) for r in edges),
        ),
    )
