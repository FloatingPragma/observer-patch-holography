"""Check both sides of each electric payment on a separately booked tree."""

from functools import lru_cache

from ....reciprocal_seam.electric import CHARGE_THIRDS, swap_term


@lru_cache(maxsize=32)
def rail(capacity):
    """Move one lower down the trunk, with one lower at each interior branch."""
    if capacity < 1:
        raise ValueError("Empty trunk")
    labels = [5]+[0]*capacity
    edges = [(i, i+1) for i in range(capacity)]
    for site in range(1, capacity):
        edges.append((site, len(labels)))
        labels.append(5)
    tip = capacity
    for j in range(3*capacity):
        edges.append((tip, len(labels)))
        tip = len(labels)
        labels.append(j % 3+1)
    records = []
    for k in range(capacity+1):
        ids = labels.copy()
        ids[0], ids[k] = ids[k], ids[0]
        q = [CHARGE_THIRDS[i] for i in ids]
        flux = [0]*len(edges)
        for e in reversed(range(len(edges))):
            i, j = edges[e]
            flux[e] = -q[j]
            q[i] += q[j]
        if q[0]:
            raise ValueError("Unpaid exterior")
        records.append((tuple(ids), tuple(flux)))
    return tuple(records)


def step(record, i):
    labels, flux = map(list, record)
    term = swap_term(labels[i], labels[i+1], flux[i])
    labels[i], labels[i+1], flux[i] = term.left, term.right, term.flux
    return tuple(labels), tuple(flux)


def audit(capacity):
    records = rail(capacity)
    prices = []
    for k, (labels, fields) in enumerate(records):
        if k:
            before, after = records[k-1], (labels, fields)
            if step(before, k-1) != after or step(after, k-1) != before:
                raise ValueError("Irreversible field transfer")
        prices.append(sum(v*v for v in fields)+(k*CHARGE_THIRDS[5])**2)
    if len(set(prices)) != 1:
        raise ValueError("Unpaid tree field")
    return dict(capacity=capacity, sites=len(records[0][0]), price=prices[0])


def tree(word):
    """Outward readings on a balanced tree of seats including its root stem."""
    if not word or any(v not in (0, 1) for v in word):
        raise ValueError("Expected binary stock records")
    if len(word) == 1:
        return ((1, word[0]),)
    n = len(word)//2
    return ((len(word), sum(word)), *tree(word[:n]), *tree(word[n:]))


def price(word, *, limit=33):
    """Check a complete word against the tree and its independently routed rails."""
    total = 0
    for capacity, k in tree(word):
        if k > limit:
            raise ValueError("Exceeded the booked supply")
        _, fields = rail(min(capacity, limit))[k]
        total += (k*CHARGE_THIRDS[5])**2+sum(v*v for v in fields)
    return total
